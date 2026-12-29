///|
/// A peak of the cubic displacement interpolant on a selected time window.
/// Adjacent samples bracket the candidate. A root of the interpolant
/// is an estimate, not an exact extremum of the continuous oscillator.
#derive(ToJson)
pub(all) struct TimedPeak {
  dof : Int32
  time : Double
  value : Double
  left_sample : Int32
  right_sample : Int32
}

///|
pub extend TimedPeak with ToJson::{to_json}

///|
fn Curve::candidates(
  self : Curve,
  start : Double,
  end : Double,
) -> Array[Double] raise Error {
  let scale = number(self.b.abs().max(self.c.abs()).max(self.d.abs()))
  let out = [start]
  if scale > 0.0 {
    let a = 3.0 * (self.d / scale)
    let b = 2.0 * (self.c / scale)
    let c = self.b / scale
    let roots = []
    if a == 0.0 {
      if b != 0.0 {
        roots.push(-c / b)
      }
    } else {
      let disc = b * b - 4.0 * a * c
      if disc > 0.0 {
        let s = disc.sqrt()
        let q = if b < 0.0 { -0.5 * (b - s) } else { -0.5 * (b + s) }
        roots.push(q / a)
        roots.push(c / q)
      }
    }
    roots.sort()
    for t in roots {
      if t > 0.0 && t < 1.0 {
        let stamp = self.start + self.width * t
        if stamp > start && stamp < end {
          out.push(stamp)
        }
      }
    }
  }
  out.push(end)
  out
}

///|
/// Inspect, for example, just the free vibration after the last axle exits.
/// Ties on absolute displacement keep the earlier occurrence.
pub fn Response::window_peaks(
  self : Response,
  start : Double,
  end : Double,
) -> Array[TimedPeak] raise Error {
  self.check_dimensions()
  guard 0.0 <= start && start < end && end <= self.time[self.time.length() - 1] else {
    raise BadCrossing("peak window must lie inside the recorded history")
  }
  let out : Array[TimedPeak] = []
  for r in self.traces {
    let mut value = 0.0
    let mut time = start
    let mut index = -1
    for i in 1..<self.time.length() {
      let a = self.time[i - 1].max(start)
      let b = self.time[i].min(end)
      if a >= b {
        continue
      }
      let c = curve(self.time, r, i - 1)
      for x in c.candidates(a, b) {
        let y = if x == self.time[i] {
          number(r.displacement[i])
        } else {
          c.at(x)
        }
        if index < 0 || y.abs() > value.abs() {
          index = i - 1
          value = y
          time = x
        }
      }
    }
    guard index >= 0 else { raise BadCrossing("no interval intersects window") }
    out.push({
      dof: r.dof,
      time,
      value,
      left_sample: index,
      right_sample: index + 1,
    })
  }
  out
}
