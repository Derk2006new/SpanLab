///|
/// Error of two displacement histories on a common time domain.
/// RMS and correlation are continuous-time integrals of cubic Hermite
/// interpolants. No sample count or time-step weighting is implicit.
#derive(ToJson)
pub(all) struct Difference {
  dof : Int32
  rms_previous : Double
  rms_current : Double
  rms_difference : Double
  relative_rms : Double?
  similarity : Double?
  change_in_peak : Double
  change_in_arrival : Double
  static_peak_change : Double
}

///|
pub extend Difference with ToJson::{to_json}

///|
priv struct Curve {
  start : Double
  width : Double
  a : Double
  b : Double
  c : Double
  d : Double
}

///|
fn curve(time : Array[Double], r : History, i : Int32) -> Curve raise Error {
  let h = time[i + 1] - time[i]
  guard h > 0.0 else { raise BadCrossing("time must be strictly increasing") }
  let a = r.displacement[i]
  let delta = r.displacement[i + 1] - a
  let b = h * r.velocity[i]
  let end = h * r.velocity[i + 1]
  {
    start: time[i],
    width: h,
    a,
    b,
    c: 3.0 * delta - 2.0 * b - end,
    d: b + end - 2.0 * delta,
  }
}

///|
fn Curve::at(self : Curve, x : Double) -> Double raise Error {
  let t = (x - self.start) / self.width
  number(((self.d * t + self.c) * t + self.b) * t + self.a)
}

///|
fn Response::check_dimensions(self : Response) -> Unit raise Error {
  let n = self.time.length()
  guard n >= 2 &&
    self.time[0] == 0.0 &&
    self.traces.length() == self.indicators.length() else {
    raise BadCrossing("inconsistent response dimensions")
  }
  for i, t in self.time {
    guard number(t) >= 0.0 && (i == 0 || self.time[i - 1] < t) else {
      raise BadCrossing("unordered response times")
    }
  }
  for j, r in self.traces {
    guard r.displacement.length() == n &&
      r.velocity.length() == n &&
      self.indicators[j].dof == r.dof else {
      raise BadCrossing("inconsistent response record")
    }
  }
}

///|
/// Interpolate a displacement trace for a user-specified increasing
/// sequence of observation times without stepping across an axle event.
pub fn Response::resample(
  self : Response,
  dof : Int32,
  times : Array[Double],
) -> Array[Double] raise Error {
  self.check_dimensions()
  let mut row = -1
  for j, r in self.traces {
    if r.dof == dof {
      row = j
    }
  }
  guard row >= 0 else { raise BadCrossing("coordinate not observed") }
  let end = self.time[self.time.length() - 1]
  let trace = self.traces[row]
  let mut i = 0
  let out = []
  for j, t in times {
    guard t >= 0.0 && t <= end && (j == 0 || times[j - 1] < t) else {
      raise BadCrossing(
        "expect increasing interpolation times within the response",
      )
    }
    while i + 2 < self.time.length() && self.time[i + 1] < t {
      i += 1
    }
    out.push(curve(self.time, trace, i).at(t))
  }
  out
}

///|
priv struct Integral {
  mut value : Double
  mut carry : Double
}

///|
fn Integral::add(self : Integral, v : Double) -> Unit raise Error {
  let y = v - self.carry
  let t = number(self.value + y)
  self.carry = t - self.value - y
  self.value = t
}

///|
/// Integrate the squares and product directly on every common piece.
/// Squaring the difference avoids subtracting nearly equal energies.
fn compare_trace(
  old : Response,
  fresh : Response,
  channel : Int32,
  duration : Double,
) -> Difference raise Error {
  let a = old.traces[channel]
  let b = fresh.traces[channel]
  guard a.dof == b.dof else {
    raise BadCrossing("observations do not correspond")
  }
  let integrals : Array[Integral] = Array::makei(4, _ => {
    value: 0.0,
    carry: 0.0,
  })
  let abscissas = [
    -0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526,
  ]
  let weights = [
    0.34785484513745385, 0.6521451548625461, 0.6521451548625461, 0.34785484513745385,
  ]
  let mut i = 0
  let mut j = 0
  let mut left = 0.0
  while left < duration {
    let ta = old.time[i + 1]
    let tb = fresh.time[j + 1]
    let right = ta.min(tb)
    let c1 = curve(old.time, a, i)
    let c2 = curve(fresh.time, b, j)
    let h = (right - left) * 0.5
    for k, z in abscissas {
      let t = left + h * (1.0 + z)
      let x = c1.at(t)
      let y = c2.at(t)
      let w = weights[k] * h / duration
      integrals[0].add(w * x * x)
      integrals[1].add(w * y * y)
      integrals[2].add(w * (x - y) * (x - y))
      integrals[3].add(w * x * y)
    }
    if right == ta {
      i += 1
    }
    if right == tb {
      j += 1
    }
    left = right
  }
  let rms_previous = number(integrals[0].value.sqrt())
  let rms_current = number(integrals[1].value.sqrt())
  let rms_difference = number(integrals[2].value.sqrt())
  let relative_rms = if rms_current > 0.0 {
    Some(number(rms_difference / rms_current))
  } else {
    None
  }
  let similarity = if rms_previous > 0.0 && rms_current > 0.0 {
    let rho = number(integrals[3].value / rms_previous / rms_current)
    Some(rho.max(-1.0).min(1.0))
  } else {
    None
  }
  let first = old.indicators[channel]
  let second = fresh.indicators[channel]
  {
    dof: a.dof,
    rms_previous,
    rms_current,
    rms_difference,
    relative_rms,
    similarity,
    change_in_peak: number(second.signed_peak.abs() - first.signed_peak.abs()),
    change_in_arrival: number(second.peak_time - first.peak_time),
    static_peak_change: number(
      second.static_peak.value.abs() - first.static_peak.value.abs(),
    ),
  }
}

///|
/// A difference is meaningful only for corresponding probes on the
/// same trip. The meshes and the integration grids may differ freely.
pub fn Response::compare(
  self : Response,
  other : Response,
) -> Array[Difference] raise Error {
  self.check_dimensions()
  other.check_dimensions()
  let end1 = self.time[self.time.length() - 1]
  let end2 = other.time[other.time.length() - 1]
  guard self.speed == other.speed &&
    self.traces.length() == other.traces.length() &&
    (self.exit_time - other.exit_time).abs() <= 1.0e-10 * self.exit_time &&
    (end1 - end2).abs() <= 1.0e-10 * end1 else {
    raise BadCrossing(
      "compare histories at identical speed, path length and duration",
    )
  }
  let out = []
  for i in 0..<self.traces.length() {
    out.push(compare_trace(self, other, i, end1.min(end2)))
  }
  out
}
