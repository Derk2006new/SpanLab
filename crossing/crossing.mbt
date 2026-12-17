///|
pub(all) suberror CrossingError {
  BadCrossing(String)
  Resolution(String)
  Overflow(String)
}

///|
fn number(x : Double) -> Double raise Error {
  guard !x.is_nan() && !x.is_inf() else {
    raise Overflow("nonfinite moving force response")
  }
  x
}

///|
/// Travel and ring-down options. dt is the maximum output interval.
/// Each axle arrival and departure is retained on the output grid.
pub(all) struct Run {
  speed : Double
  dt : Double
  damping : Double
  tail : Double
} derive(FromJson, ToJson)

///|
pub extend Run with ToJson::{to_json}

///|
pub extend Run with @json.FromJson::{from_json}

///|
pub(all) struct History {
  dof : Int32
  quasi_static : Array[Double]
  displacement : Array[Double]
  velocity : Array[Double]
  acceleration : Array[Double]
} derive(ToJson)

///|
pub extend History with ToJson::{to_json}

///|
pub(all) struct Indicator {
  dof : Int32
  static_peak : @study.Peak
  signed_peak : Double
  peak_time : Double
  after_exit : Bool
  amplification : Double?
  max_modal_static_error : Double
} derive(ToJson)

///|
pub extend Indicator with ToJson::{to_json}

///|
pub(all) struct Response {
  speed : Double
  exit_time : Double
  time : Array[Double]
  frequencies_hz : Array[Double]
  traces : Array[History]
  indicators : Array[Indicator]
} derive(ToJson)

///|
pub extend Response with ToJson::{to_json}

///|
/// Reuse both the full static influence lines and the projected polynomial
/// force histories at every speed. The prepared vectors are immutable
/// snapshots; later edits to the input model do not affect a run.
pub struct Bridge {
  priv modes : Array[@dynamics.Mode]
  priv reference : @study.Passage
  priv force : @study.Projection
  priv dofs : Array[Int32]
}

///|
fn as_field(m : @dynamics.Mode, ends : Array[Int32]) -> @study.VirtualMotion {
  let hinges : Map[Int32, Double] = Map([])
  for j, k in ends {
    hinges[k] = m.hinge_rotations[j]
  }
  { nodal: m.shape, hinges, }
}

///|
pub fn prepare(
  model : @frame.Model,
  path : Array[@study.Leg],
  axles : Array[@study.Axle],
  dofs : Array[Int32],
  count : Int32,
  nodal~ : Array[Double] = [],
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> Bridge raise Error {
  guard count > 0 && count <= 96 && !dofs.is_empty() && dofs.length() <= 64 else {
    raise BadCrossing("expected 1..96 modes and 1..64 observation DOFs")
  }
  for leg in path {
    guard leg.bar >= 0 &&
      leg.bar < model.members.length() &&
      model.members[leg.bar].density > 0.0 &&
      !model.members[leg.bar].truss else {
      raise BadCrossing("moving forces must travel on positive-mass beams")
    }
  }
  // All results are increments about an equilibrated reference position.
  let base : @frame.Model = {
    ..model,
    supports: model.supports.map(p => { dof: p.dof, value: 0.0, }),
  }
  let dynamic_system = @dynamics.prepare(base, nodal~)
  let modes = dynamic_system.modes(count)
  let ends = dynamic_system.hinge_ends()
  let vectors = modes.map(m => as_field(m, ends))
  let force = @study.project(base, path, axles, vectors, fx~, fy~)
  let probes : Array[@study.Probe] = dofs.map(i => {
    name: "dof-" + i.to_string(),
    kind: "displacement",
    index: i,
    x: 0.0,
    right: true,
  })
  let reference = @study.moving(
    base,
    @frame.empty_load(),
    path,
    axles,
    probes,
    fx~,
    fy~,
  )
  { modes, force, reference, dofs: dofs.copy(), }
}

///|
priv struct Grid {
  first : Double
  last : Double
  steps : Int32
}

///|
/// Lay out an output grid anchored at genuine changes in contact. Rounding
/// a path event to the nearest time tick would smear the forcing across a joint.
fn Bridge::grid(self : Bridge, run : Run) -> Array[Grid] raise Error {
  for x in [run.speed, run.dt, run.damping, run.tail] {
    ignore(number(x))
  }
  guard run.speed > 0.0 &&
    run.dt > 0.0 &&
    run.tail >= 0.0 &&
    run.damping >= 0.0 &&
    run.damping <= 2.0 else {
    raise BadCrossing(
      "positive speed and dt, nonnegative tail and damping in [0,2] required",
    )
  }
  let freq = self.modes[self.modes.length() - 1].frequency_hz
  let width = run.dt.min(0.05 / freq)
  let knots = self.force.events
  let n = knots.length()
  let spans : Array[Grid] = []
  let mut total = 1
  let mut first = 0.0
  for i in 1..<=n {
    if i == n && run.tail == 0.0 {
      break
    }
    let last = if i == n { first + run.tail } else { knots[i] / run.speed }
    let steps = @math.ceil((last - first) / width)
    guard last > first && steps >= 1.0 && steps <= 100000.0 else {
      raise Resolution("unrepresentable or excessive samples between events")
    }
    let size = steps.to_int()
    total += size
    guard total <= 100000 &&
      total * self.dofs.length() <= 400000 &&
      total.to_int64() *
      self.modes.length().to_int64() *
      self.dofs.length().to_int64() <=
      12000000L else {
      raise Resolution("crossing time history exceeds work budget")
    }
    spans.push({ first, last, steps: size, })
    first = last
  }
  guard spans.length() * self.modes.length() <= 32768 else {
    raise Resolution("too many modal transitions")
  }
  spans
}

///|
fn Bridge::history(self : Bridge, time : Array[Double]) -> Array[History] {
  self.dofs.map(dof => {
    dof,
    quasi_static: Array::make(time.length(), 0.0),
    displacement: Array::make(time.length(), 0.0),
    velocity: Array::make(time.length(), 0.0),
    acceleration: Array::make(time.length(), 0.0),
  })
}

///|
fn accumulate(
  traces : Array[History],
  modal_static : Array[Array[Double]],
  shape : Array[Double],
  oscillator : Oscillator,
  sample : Int32,
  force : Double,
) -> Unit raise Error {
  let w = oscillator.omega
  let displacement = oscillator.x / w / w
  let velocity = oscillator.y / w
  let acceleration = force -
    oscillator.x -
    2.0 * oscillator.damping * oscillator.y
  for j, r in traces {
    let factor = shape[r.dof]
    r.displacement[sample] = number(
      r.displacement[sample] + factor * displacement,
    )
    r.velocity[sample] = number(r.velocity[sample] + factor * velocity)
    r.acceleration[sample] = number(
      r.acceleration[sample] + factor * acceleration,
    )
    let row = modal_static[j]
    row[sample] = number(row[sample] + factor * force / w / w)
  }
}

///|
fn evolve(
  spans : Array[Grid],
  traces : Array[History],
  modal_static : Array[Array[Double]],
  mode : @dynamics.Mode,
  track : @study.Track,
  damping : Double,
) -> Unit raise Error {
  let osc : Oscillator = { omega: mode.omega, damping, x: 0.0, y: 0.0, }
  accumulate(traces, modal_static, mode.shape, osc, 0, track.values[0])
  let mut index = 0
  for i, g in spans {
    let on_path = i < track.pieces.length()
    let p : @study.Cubic = if on_path {
      track.pieces[i]
    } else {
      { x0: 0.0, x1: 1.0, c0: 0.0, c1: 0.0, c2: 0.0, c3: 0.0, }
    }
    let step = (g.last - g.first) / g.steps.to_double()
    let op = osc.transition(step)
    let h = 2.0 / g.steps.to_double()
    for j in 0..<g.steps {
      let f = osc.advance(op, p, h * j.to_double() - 1.0, h)
      // At a jump only acceleration is discontinuous. Use the actual
      // event load, while integrating each open interval with its own jet.
      let at = if on_path && j + 1 == g.steps { track.values[i + 1] } else { f }
      index += 1
      accumulate(traces, modal_static, mode.shape, osc, index, at)
    }
  }
}

///|
fn summarize(
  history : History,
  reference : @study.Track,
  approximate : Array[Double],
  time : Array[Double],
  exit_time : Double,
) -> Indicator raise Error {
  let mut peak = 0
  let mut error = 0.0
  for i, v in history.displacement {
    if v.abs() > history.displacement[peak].abs() {
      peak = i
    }
    error = error.max(number(approximate[i] - history.quasi_static[i]).abs())
  }
  let static_peak = if reference.minimum.value.abs() >=
    reference.maximum.value.abs() {
    reference.minimum
  } else {
    reference.maximum
  }
  let signed_peak = history.displacement[peak]
  let amplification = if static_peak.value == 0.0 {
    None
  } else {
    Some(number((signed_peak / static_peak.value).abs()))
  }
  {
    dof: history.dof,
    static_peak,
    signed_peak,
    peak_time: time[peak],
    after_exit: time[peak] > exit_time,
    amplification,
    max_modal_static_error: error,
  }
}

///|
/// Modal moving-force analysis, initially at rest. The polynomial force
/// on each event interval is propagated without a linear-ramp approximation.
/// Envelope peaks are sampled, not exact extrema in continuous time.
pub fn Bridge::run(self : Bridge, run : Run) -> Response raise Error {
  let spans = self.grid(run)
  let events = self.force.events
  let exit_time = events[events.length() - 1] / run.speed
  let time = [0.0]
  let position = [0.0]
  for i, g in spans {
    for j in 1..<=g.steps {
      let t = j.to_double() / g.steps.to_double()
      let end = j == g.steps
      let stamp = if end { g.last } else { g.first + (g.last - g.first) * t }
      guard stamp > time[time.length() - 1] else {
        raise Resolution("consecutive samples not representable")
      }
      time.push(number(stamp))
      let x = if i + 1 >= events.length() {
        -1.0
      } else if end {
        events[i + 1]
      } else {
        events[i] + (events[i + 1] - events[i]) * t
      }
      position.push(x)
    }
  }
  let traces = self.history(time)
  for j, x in position {
    let values = self.reference.sample(x)
    for k, r in traces {
      r.quasi_static[j] = values[k]
    }
  }
  let approximation = Array::makei(traces.length(), _ => {
    Array::make(time.length(), 0.0)
  })
  for j, m in self.modes {
    evolve(spans, traces, approximation, m, self.force.tracks[j], run.damping)
  }
  let indicators = []
  for j, r in traces {
    indicators.push(
      summarize(r, self.reference.tracks[j], approximation[j], time, exit_time),
    )
  }
  {
    speed: run.speed,
    exit_time,
    time,
    frequencies_hz: self.modes.map(m => m.frequency_hz),
    traces,
    indicators,
  }
}
