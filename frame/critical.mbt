///|
/// A section station. Two stations can have the same x at a point load.
#derive(ToJson)
pub(all) struct Station {
  x : Double
  right : Bool
  value : Section
}

///|
pub extend Station with ToJson::{to_json}

///|
fn unique(values : Array[Double]) -> Array[Double] {
  values.sort()
  let out : Array[Double] = []
  for x in values {
    if out.is_empty() || x != out[out.length() - 1] {
      out.push(x)
    }
  }
  out
}

///|
fn Field::breaks(self : Field) -> Array[Double] raise FrameError {
  guard self.lines.length() <= 2048 &&
    self.points.length() <= 4096 - 2 * self.lines.length() else {
    raise InvalidStation("too many load intervals for critical-section search")
  }
  let xs = [0.0, self.el.direction.span]
  for q in self.lines {
    xs.push(q.x0)
    xs.push(q.x1)
  }
  for p in self.points {
    xs.push(p.x)
  }
  unique(xs)
}

///|
/// Return the intensity values on the *interior* of [a,b] extrapolated to
/// its ends. A load ending at a must not enter the polynomial on its right.
fn Field::intensities(
  self : Field,
  a : Double,
  b : Double,
) -> (Double, Double, Double, Double) raise FrameError {
  let mut x0 = 0.0
  let mut x1 = 0.0
  let mut y0 = 0.0
  let mut y1 = 0.0
  for q in self.lines {
    if q.x0 <= a && b <= q.x1 {
      let (xa, ya) = q.intensity(a)
      let (xb, yb) = q.intensity(b)
      x0 += xa
      x1 += xb
      y0 += ya
      y1 += yb
    }
  }
  check_finite([x0, x1, y0, y1], "piecewise load intensities")
  (x0, x1, y0, y1)
}

///|
fn interior(roots : Array[Double], t : Double) -> Unit {
  if t > 0.0 && t < 1.0 {
    roots.push(t)
  }
}

///|
/// Normalize coefficients first. The second quadratic root uses the product
/// of the roots to avoid subtracting two nearly equal floating-point values.
fn stationary(
  roots : Array[Double],
  aa : Double,
  bb : Double,
  cc : Double,
) -> Unit raise FrameError {
  check_finite([aa, bb, cc], "section polynomial")
  let scale = aa.abs().max(bb.abs()).max(cc.abs())
  if scale == 0.0 {
    return
  }
  let a = aa / scale
  let b = bb / scale
  let c = cc / scale
  if a == 0.0 {
    if b != 0.0 {
      interior(roots, -c / b)
    }
    return
  }
  let disc = b * b - 4.0 * a * c
  if disc < 0.0 {
    return
  }
  if disc == 0.0 {
    interior(roots, -0.5 * b / a)
  } else {
    let q = -0.5 * (b + (if b >= 0.0 { disc.sqrt() } else { -disc.sqrt() }))
    interior(roots, q / a)
    if q != 0.0 {
      interior(roots, c / q)
    }
  }
}

///|
/// Enumerate the complete candidate set for extrema of axial force, shear
/// and bending moment. Include both sides of every point load and split at
/// each line-load boundary. On each open interval qx and qy are linear,
/// giving linear derivatives for N and V and a quadratic derivative for M.
/// The stations also carry displacements, whose extrema need not occur here.
pub fn critical_sections(
  model : Model,
  load : Load,
  solved : Solution,
  index : Int32,
) -> Array[Station] raise Error {
  let row = field(model, load, solved, index)
  let bounds = row.breaks()
  let out : Array[Station] = []
  for i, a in bounds {
    let split = row.points.any(p => p.x == a)
    let last = i + 1 == bounds.length()
    if split || last {
      out.push({ x: a, right: false, value: row.at(a, false), })
    }
    if last && !split {
      break
    }
    let start = row.at(a, true)
    out.push({ x: a, right: true, value: start, })
    if last {
      break
    }
    let b = bounds[i + 1]
    let h = b - a
    let (x0, x1, y0, y1) = row.intensities(a, b)
    let roots = []
    stationary(roots, 0.0, x1 - x0, x0)
    stationary(roots, 0.0, y1 - y0, y0)
    stationary(roots, (0.5 * y1 - 0.5 * y0) * h, h * y0, start.shear)
    let mut previous = a
    for t in unique(roots) {
      let x = a + h * t
      if x > previous && x < b {
        out.push({ x, right: true, value: row.at(x, true), })
        previous = x
      }
    }
  }
  out
}
