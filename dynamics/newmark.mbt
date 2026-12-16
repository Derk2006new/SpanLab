///|
fn accept_series(
  samples : Array[Double],
  previous : Int32,
) -> Int32 raise DynamicError {
  guard samples.length() >= 2 &&
    samples.length() <= 200000 &&
    (previous == 0 || samples.length() == previous) else {
    raise InvalidExcitation(
      "all active histories must have the same 2..200000 samples",
    )
  }
  guard valid(samples) else {
    raise InvalidExcitation("non-finite time-series sample")
  }
  samples.length()
}

///|
fn System::validate_input(
  self : System,
  input : HistoryInput,
) -> (Int32, Array[Int32]) raise {
  damping_valid(input.alpha, input.beta)
  self.check_probes(input.probes)
  guard finite(input.dt) &&
    input.dt > 0.0 &&
    finite(input.dt * input.dt) &&
    input.dt * input.dt * 0.25 > 0.0 else {
    raise ParameterError("time step must be positive and representable")
  }
  let mut count = 0
  if !input.base_x.is_empty() {
    count = accept_series(input.base_x, count)
  }
  if !input.base_y.is_empty() {
    count = accept_series(input.base_y, count)
  }
  guard input.loads.length() <= 4096 else {
    raise DynamicLimit("too many simultaneous load histories")
  }
  let ids = []
  for force in input.loads {
    count = accept_series(force.values, count)
    ids.push(self.actuator(force.dof))
  }
  guard count > 0 else { raise InvalidExcitation("no excitation samples") }
  let n = self.dimension().to_int64()
  let steps = count.to_int64()
  let probes = input.probes.length().to_int64()
  guard steps * n * (n + probes) <= 50000000L &&
    steps * probes <= 1000000L &&
    steps * ids.length().to_int64() <= 4000000L else {
    raise DynamicLimit(
      "too many time steps, actuators or observed degrees of freedom",
    )
  }
  (count, ids)
}

///|
fn at_or_zero(values : Array[Double], i : Int32) -> Double {
  if values.is_empty() {
    0.0
  } else {
    values[i]
  }
}

///|
fn System::force(
  self : System,
  input : HistoryInput,
  ids : Array[Int32],
  i : Int32,
) -> Array[Double] raise DynamicError {
  let gx = at_or_zero(input.base_x, i)
  let gy = at_or_zero(input.base_y, i)
  let f = Array::makei(self.dimension(), j => -self.bx[j] * gx - self.by[j] * gy)
  for k, j in ids {
    f[j] += input.loads[k].values[i]
  }
  check_numeric(f)
  f
}

///|
priv struct State {
  u : Array[Double]
  v : Array[Double]
  a : Array[Double]
  f : Array[Double]
}

///|
fn System::advance(
  self : System,
  previous : State,
  f : Array[Double],
  dt : Double,
  damping : Array[Double],
  factor : @algebra.Factor,
) -> State raise {
  let n = self.dimension()
  let half = 0.5 * dt
  let quarter_step2 = half * half
  let u = Array::makei(n, j => {
    previous.u[j] + dt * previous.v[j] + quarter_step2 * previous.a[j]
  })
  let v = Array::makei(n, j => previous.v[j] + half * previous.a[j])
  let ku = @algebra.matvec(self.k, u, n)
  let cv = @algebra.matvec(damping, v, n)
  let a = factor.solve(Array::makei(n, j => f[j] - ku[j] - cv[j]))
  for j in 0..<n {
    u[j] += quarter_step2 * a[j]
    v[j] += half * a[j]
  }
  check_numeric(u)
  check_numeric(v)
  { u, v, a, f, }
}

///|
fn System::sample(
  self : System,
  traces : Array[Trace],
  step : State,
  gx : Double,
  gy : Double,
) -> Unit raise DynamicError {
  for trace in traces {
    let dof = trace.dof
    let u = self.component(dof, step.u)
    let v = self.component(dof, step.v)
    let a = self.component(dof, step.a)
    let absolute = match dof % 3 {
      0 => a + gx
      1 => a + gy
      _ => a
    }
    check_numeric([u, v, a, absolute])
    trace.displacement.push(u)
    trace.velocity.push(v)
    trace.acceleration.push(a)
    trace.absolute_acceleration.push(absolute)
  }
}

///|
fn quadratic(matrix : Array[Double], value : Array[Double]) -> Double raise {
  let product = @algebra.matvec(matrix, value, value.length())
  @algebra.dot(product, value)
}

///|
/// Direct Newmark integration (gamma=1/2, beta_N=1/4). Use a sufficiently
/// small time step for phase accuracy even though the method is stable.
/// Supports move together under a supplied base acceleration. The first
/// sample supplies the t=0 force and the initial acceleration is solved
/// from equilibrium; displacements and velocities start at zero.
pub fn System::history(self : System, input : HistoryInput) -> History raise {
  let (count, ids) = self.validate_input(input)
  let n = self.dimension()
  let dt = input.dt
  let half = dt * 0.5
  let damping = Array::makei(n * n, i => {
    input.alpha * self.m[i] + input.beta * self.k[i]
  })
  let effective = Array::makei(n * n, i => {
    self.m[i] + half * damping[i] + half * half * self.k[i]
  })
  let factor = @algebra.factor(effective, n)
  let f = self.force(input, ids, 0)
  let mut state : State = {
    u: Array::make(n, 0.0),
    v: Array::make(n, 0.0),
    a: @algebra.factor(self.m, n).solve(f),
    f,
  }
  let traces = input.probes.map(dof => Trace::{
    dof,
    displacement: [],
    velocity: [],
    acceleration: [],
    absolute_acceleration: [],
  })
  let time = Array::makei(count, i => dt * i.to_double())
  let kinetic = Array::make(count, 0.0)
  let elastic = Array::make(count, 0.0)
  let work = Array::make(count, 0.0)
  let dissipated = Array::make(count, 0.0)
  let mut max_balance_error = 0.0
  self.sample(
    traces,
    state,
    at_or_zero(input.base_x, 0),
    at_or_zero(input.base_y, 0),
  )
  for i in 1..<count {
    let next = self.advance(
      state,
      self.force(input, ids, i),
      dt,
      damping,
      factor,
    )
    self.sample(
      traces,
      next,
      at_or_zero(input.base_x, i),
      at_or_zero(input.base_y, i),
    )
    kinetic[i] = 0.5 * quadratic(self.m, next.v)
    elastic[i] = 0.5 * quadratic(self.k, next.u)
    let avg = Array::makei(n, j => 0.5 * state.v[j] + 0.5 * next.v[j])
    let force_avg = Array::makei(n, j => 0.5 * state.f[j] + 0.5 * next.f[j])
    work[i] = work[i - 1] + dt * @algebra.dot(force_avg, avg)
    dissipated[i] = dissipated[i - 1] + dt * quadratic(damping, avg)
    let balance = kinetic[i] + elastic[i] + dissipated[i] - work[i]
    check_numeric([time[i], work[i], dissipated[i], balance])
    max_balance_error = max_balance_error.max(balance.abs())
    state = next
  }
  { time, traces, kinetic, elastic, dissipated, work, max_balance_error, }
}
