///|
/// Linear base acceleration between adjacent samples. The observation
/// grid is refined uniformly by subdivisions without changing that input.
#derive(FromJson, ToJson)
pub(all) struct SpectrumInput {
  dt : Double
  acceleration : Array[Double]
  periods : Array[Double]
  damping : Double
  subdivisions : Int32
}

///|
pub extend SpectrumInput with ToJson::{to_json}

///|
pub extend SpectrumInput with @json.FromJson::{from_json}

///|
/// Positive magnitudes, with the first time each grid maximum occurs.
/// A zero period identifies a rigid oscillator and reports the ground peak.
#derive(ToJson)
pub(all) struct Peak {
  period : Double
  displacement : Double
  velocity : Double
  absolute_acceleration : Double
  pseudo_velocity : Double
  pseudo_acceleration : Double
  displacement_time : Double
  velocity_time : Double
  acceleration_time : Double
}

///|
pub extend Peak with ToJson::{to_json}

///|
fn multiply4(left : Array[Double], right : Array[Double]) -> Array[Double] {
  Array::makei(16, i => {
    let r = i / 4 * 4
    let j = i % 4
    left[r] * right[j] +
    left[r + 1] * right[4 + j] +
    left[r + 2] * right[8 + j] +
    left[r + 3] * right[12 + j]
  })
}

///|
/// In sample-local time s in [0,1], use state [omega^2*u, omega*v,
/// ground acceleration, change of ground acceleration]. The 4x4 matrix
/// exponential propagates a complete linear ramp, including its forcing.
/// Scaling and squaring avoids divisions by the damped natural frequency,
/// so zero damping and critical damping follow the same implementation.
fn ramp_transition(
  theta : Double,
  zeta : Double,
) -> Array[Double] raise DynamicError {
  let mut scale = 1.0
  let mut count = 0
  let bound = 1.0.max(theta * (2.0 + 2.0 * zeta))
  while bound * scale > 0.25 {
    scale *= 0.5
    count += 1
  }
  let op = Array::make(16, 0.0)
  op[1] = theta * scale
  op[4] = -theta * scale
  op[5] = -2.0 * zeta * theta * scale
  op[6] = -theta * scale
  op[11] = scale
  let mut out = Array::makei(16, i => if i % 5 == 0 { 1.0 } else { 0.0 })
  let mut term = out.copy()
  // ||op||_inf <= 1/4; the tail after order 16 is bounded by
  // exp(1/4)*(1/4)^17/17!, below 3e-25.
  for p in 1..<=16 {
    term = multiply4(term, op)
    for j in 0..<16 {
      term[j] /= p.to_double()
      out[j] += term[j]
    }
  }
  for _ in 0..<count {
    out = multiply4(out, out)
  }
  check_numeric(out)
  out
}

///|
fn ground_peak(input : SpectrumInput) -> Peak {
  let mut peak = 0.0
  let mut first = 0
  for i, a in input.acceleration {
    if a.abs() > peak {
      peak = a.abs()
      first = i
    }
  }
  {
    period: 0.0,
    displacement: 0.0,
    velocity: 0.0,
    absolute_acceleration: peak,
    pseudo_velocity: 0.0,
    pseudo_acceleration: 0.0,
    displacement_time: 0.0,
    velocity_time: 0.0,
    acceleration_time: first.to_double() * input.dt,
  }
}

///|
fn oscillator_peak(input : SpectrumInput, period : Double) -> Peak raise {
  let n = input.subdivisions
  let step_size = input.dt / n.to_double()
  let omega = 2.0 * @math.PI / period
  let theta = omega * step_size
  guard finite(theta) &&
    theta > 0.0 &&
    theta * theta > 0.0 &&
    step_size <= period * 0.25 else {
    raise ParameterError(
      "refine subdivisions: need at least four grid intervals per period",
    )
  }
  let t = ramp_transition(theta, input.damping)
  let mut x = 0.0
  let mut y = 0.0
  let mut xmax = 0.0
  let mut ymax = 0.0
  let mut amax = 0.0
  let mut ix = 0
  let mut iy = 0
  let mut ia = 0
  for i in 1..<input.acceleration.length() {
    let start = input.acceleration[i - 1]
    let delta = (input.acceleration[i] - start) / n.to_double()
    for j in 0..<n {
      let a = start + j.to_double() * delta
      let next_x = t[0] * x + t[1] * y + t[2] * a + t[3] * delta
      let next_y = t[4] * x + t[5] * y + t[6] * a + t[7] * delta
      x = next_x
      y = next_y
      let acc = (-x - 2.0 * input.damping * y).abs()
      guard finite(x) && finite(y) && finite(acc) else {
        raise DynamicNumerical("non-finite oscillator response")
      }
      let step = (i - 1) * n + j + 1
      if x.abs() > xmax {
        xmax = x.abs()
        ix = step
      }
      if y.abs() > ymax {
        ymax = y.abs()
        iy = step
      }
      if acc > amax {
        amax = acc
        ia = step
      }
    }
  }
  let pseudo_velocity = xmax / omega
  let displacement = pseudo_velocity / omega
  let velocity = ymax / omega
  check_numeric([displacement, velocity, pseudo_velocity])
  {
    period,
    displacement,
    velocity,
    absolute_acceleration: amax,
    pseudo_velocity,
    pseudo_acceleration: xmax,
    displacement_time: ix.to_double() * step_size,
    velocity_time: iy.to_double() * step_size,
    acceleration_time: ia.to_double() * step_size,
  }
}

///|
/// Evaluate peak response of unit-mass oscillators initially at rest.
/// Maxima are sampled only on the requested grid and within the record;
/// to include post-record free vibration, append measured or assumed zeros.
pub fn spectrum(input : SpectrumInput) -> Array[Peak] raise {
  let n = accept_series(input.acceleration, 0)
  guard finite(input.dt) &&
    input.dt > 0.0 &&
    finite(input.dt * n.to_double()) &&
    input.subdivisions >= 1 &&
    input.subdivisions <= 256 &&
    finite(input.damping) &&
    input.damping >= 0.0 &&
    input.damping <= 2.0 else {
    raise ParameterError(
      "invalid time step, damping [0,2] or subdivisions [1,256]",
    )
  }
  let count = input.periods.length()
  guard count > 0 &&
    count <= 8192 &&
    count.to_int64() * n.to_int64() * input.subdivisions.to_int64() <= 20000000L else {
    raise DynamicLimit("empty period list or excessive response-spectrum grid")
  }
  let result = []
  for period in input.periods {
    guard finite(period) && period >= 0.0 else {
      raise ParameterError("invalid oscillator period")
    }
    if period == 0.0 {
      result.push(ground_peak(input))
    } else {
      result.push(oscillator_peak(input, period))
    }
  }
  result
}
