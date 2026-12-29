///|
#derive(ToJson)
pub(all) struct Extreme {
  x : Double
  right : Bool
  stress : Double
  axial : Double
  moment : Double
}

///|
pub extend Extreme with ToJson::{to_json}

///|
#derive(ToJson)
pub(all) struct FiberRange {
  minimum : Extreme
  maximum : Extreme
}

///|
pub extend FiberRange with ToJson::{to_json}

///|
#derive(ToJson)
pub(all) struct StressRange {
  top : FiberRange
  bottom : FiberRange
  checked : Int32
}

///|
pub extend StressRange with ToJson::{to_json}

///|
fn range(a : Array[Extreme]) -> FiberRange {
  let mut lo = a[0]
  let mut hi = a[0]
  for v in a {
    if v.stress < lo.stress {
      lo = v
    }
    if v.stress > hi.stress {
      hi = v
    }
  }
  { minimum: lo, maximum: hi, }
}

///|
/// Between load boundaries and jumps, N is quadratic at most, M cubic.
/// dσ/dx is therefore quadratic. Solve its roots in the centered variable
/// t ∈ [-1,1], using a stable quadratic formula near double roots.
fn stationary(values : Array[Double]) -> Array[Double] {
  let d0 = values[1] - values[0]
  let d1 = values[2] - values[1]
  let d2 = values[3] - values[2]
  // Samples at -1, -1/3, 1/3 and 1. Coefficients below are dσ/dt.
  let cubic = (d2 - 2.0 * d1 + d0) * (9.0 / 16.0)
  let quad = (d2 - d0) * (9.0 / 16.0)
  let linear = 1.5 * d1 - cubic / 9.0
  let norm = (3.0 * cubic).abs().max((2.0 * quad).abs()).max(linear.abs())
  if norm == 0.0 {
    return []
  }
  let a = 3.0 * cubic / norm
  let b = 2.0 * quad / norm
  let c = linear / norm
  let roots = []
  if a.abs() < 1.0e-14 {
    if b.abs() > 1.0e-14 {
      roots.push(-c / b)
    }
  } else {
    let disc = b * b - 4.0 * a * c
    if disc >= 0.0 {
      let root = disc.sqrt()
      let q = if b >= 0.0 { -0.5 * (b + root) } else { -0.5 * (b - root) }
      if q == 0.0 {
        roots.push(0.0)
      } else {
        roots.push(q / a)
        roots.push(c / q)
      }
    }
  }
  roots.filter(t => t > -1.0 && t < 1.0)
}

///|
fn record(
  p : Properties,
  x : Double,
  right : Bool,
  s : @frame.Section,
  top : Array[Extreme],
  bottom : Array[Extreme],
) -> Unit raise Error {
  let f = p.stress(s.axial, s.moment)
  top.push({ x, right, stress: f.top, axial: s.axial, moment: s.moment, })
  bottom.push({ x, right, stress: f.bottom, axial: s.axial, moment: s.moment, })
}

///|
/// Simultaneous N and M are taken from the same section and load case.
/// Independent extrema generally occur at different positions and cannot
/// be substituted into a combined normal stress calculation.
pub fn Properties::stress_range(
  self : Properties,
  model : @frame.Model,
  load : @frame.Load,
  solution : @frame.Solution,
  bar : Int32,
) -> StressRange raise Error {
  let length = @frame.length(model, bar)
  let selected = model.members[bar]
  guard (selected.area / self.area - 1.0).abs() <= 1.0e-9 &&
    (selected.truss || (selected.inertia / self.ixx - 1.0).abs() <= 1.0e-9) else {
    raise InvalidStress("section properties disagree with the solved member")
  }
  let cuts = [0.0, length]
  for p in load.points {
    if p.bar == bar {
      cuts.push(p.x)
    }
  }
  for q in load.lines {
    if q.bar == bar {
      cuts.push(q.x0)
      cuts.push(q.x1)
    }
  }
  guard cuts.length() <= 1024 else {
    raise InvalidStress("too many member load boundaries")
  }
  cuts.sort()
  let top = []
  let bottom = []
  for i in 1..<cuts.length() {
    let a = cuts[i - 1]
    let b = cuts[i]
    if b <= a {
      continue
    }
    let left = @frame.section(model, load, solution, bar, a, right=true)
    let right = @frame.section(model, load, solution, bar, b, right=false)
    record(self, a, true, left, top, bottom)
    record(self, b, false, right, top, bottom)
    let d = (b - a) / 3.0
    let inner = @frame.sections(model, load, solution, bar, [a + d, b - d])
    let st : Array[FiberStress] = []
    for s in [left, inner[0], inner[1], right] {
      st.push(self.stress(s.axial, s.moment))
    }
    for values in [st.map(f => f.top), st.map(f => f.bottom)] {
      for t in stationary(values) {
        let x = a + 0.5 * (t + 1.0) * (b - a)
        let s = @frame.section(model, load, solution, bar, x)
        record(self, x, true, s, top, bottom)
      }
    }
  }
  guard !top.is_empty() else { raise InvalidStress("no finite interval") }
  { top: range(top), bottom: range(bottom), checked: top.length(), }
}
