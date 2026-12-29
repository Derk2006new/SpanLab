///|
/// Local field plus the global displacement components at a candidate
/// extremum. Distances are measured from the first end of a member.
#derive(ToJson)
pub(all) struct Motion {
  x : Double
  u : Double
  v : Double
  rotation : Double
  dx : Double
  dy : Double
}

///|
pub extend Motion with ToJson::{to_json}

///|
fn polynomial(a : Array[Double], x : Double) -> Double {
  let mut v = 0.0
  for i in 0..<a.length() {
    v = v * x + a[a.length() - 1 - i]
  }
  v
}

///|
/// Isolate all roots on (0,1) for polynomials through degree four.
/// Critical points recursively partition the domain into monotone pieces.
/// Include near-zero critical values conservatively because an even root
/// can fail a sign-change test. Such extra stations do not bias extrema.
fn isolate(coeff : Array[Double]) -> Array[Double] raise FrameError {
  check_finite(coeff, "motion polynomial")
  let mut scale = 0.0
  for c in coeff {
    scale = scale.max(c.abs())
  }
  if scale == 0.0 || coeff.length() <= 1 {
    return []
  }
  let a = coeff.map(c => c / scale)
  let mut n = a.length() - 1
  while n > 0 && a[n] == 0.0 {
    n -= 1
  }
  let roots = []
  if n == 0 {
    return roots
  }
  if n <= 2 {
    stationary(roots, if n == 2 { a[2] } else { 0.0 }, a[1], a[0])
    return unique(roots)
  }
  let derivative = Array::makei(n, i => (i + 1).to_double() * a[i + 1])
  let knots = isolate(derivative)
  knots.push(1.0)
  let mut prev = 0.0
  for t in knots {
    let mut lo = prev
    let mut hi = t
    let f0 = polynomial(a, lo)
    let f1 = polynomial(a, hi)
    if f1.abs() < 2.0e-14 {
      interior(roots, hi)
    }
    if f0 != 0.0 && f1 != 0.0 && (f0 < 0.0) != (f1 < 0.0) {
      for _ in 0..<60 {
        let mid = 0.5 * (lo + hi)
        if mid == lo || mid == hi {
          break
        }
        let fm = polynomial(a, mid)
        if fm == 0.0 {
          lo = mid
          hi = mid
          break
        }
        if (fm < 0.0) == (f0 < 0.0) {
          lo = mid
        } else {
          hi = mid
        }
      }
      interior(roots, 0.5 * (lo + hi))
    }
    prev = t
  }
  unique(roots)
}

///|
fn Field::turns(
  self : Field,
  a : Double,
  b : Double,
) -> Array[Double] raise FrameError {
  let (qx0, qx1, qy0, qy1) = self.intensities(a, b)
  let start = self.at(a, true)
  let h = b - a
  // N' = -qx, M' = V and V' = qy. All powers use t=(x-a)/h.
  let normal = [
    start.axial / self.el.ea + self.strain,
    -qx0 / self.el.ea * h,
    (qx0 - qx1) * 0.5 / self.el.ea * h,
    0.0,
    0.0,
  ]
  let roots = isolate(normal)
  if !self.el.bar.truss {
    // Since v' = rotation and rotation' = M/EI, the rotation
    // polynomial is also the derivative needed for transverse motion.
    let k = h / self.el.ei
    let angle = [
      start.rotation,
      start.moment * k,
      start.shear * (h * k * 0.5),
      qy0 * (h * h * k / 6.0),
      (qy1 - qy0) * (h * h * k / 24.0),
    ]
    let curvature = Array::makei(4, i => (i + 1).to_double() * angle[i + 1])
    roots.append(isolate(curvature))
    roots.append(isolate(angle))
    let c = self.el.direction.c
    let s = self.el.direction.s
    roots.append(isolate(Array::makei(5, i => c * normal[i] - s * angle[i])))
    roots.append(isolate(Array::makei(5, i => s * normal[i] + c * angle[i])))
  } else {
    // The transverse displacement of a truss interpolates the end
    // translations. Distributed axial forces still give a nonlinear u.
    let c = self.el.direction.c
    let s = self.el.direction.s
    stationary(
      roots,
      c * normal[2],
      c * normal[1],
      c * normal[0] - s * start.rotation,
    )
    stationary(
      roots,
      s * normal[2],
      s * normal[1],
      s * normal[0] + c * start.rotation,
    )
  }
  let positions = []
  for t in unique(roots) {
    let x = a + t * h
    if x > a && x < b {
      positions.push(x)
    }
  }
  positions
}

///|
/// Extrema of u, v, rotation, dx and dy, including load boundaries.
/// Each component must be compared separately. This set is not intended
/// for extrema of the Euclidean displacement magnitude.
pub fn motion_sections(
  model : Model,
  load : Load,
  solved : Solution,
  index : Int32,
) -> Array[Motion] raise Error {
  let row = field(model, load, solved, index)
  let bounds = row.breaks()
  let xs = [0.0]
  for i in 1..<bounds.length() {
    xs.append(row.turns(bounds[i - 1], bounds[i]))
    xs.push(bounds[i])
  }
  let axis = row.el.direction
  let out : Array[Motion] = []
  for x in unique(xs) {
    let f = row.at(x, true)
    let dx = axis.c * f.u - axis.s * f.v
    let dy = axis.s * f.u + axis.c * f.v
    check_finite([dx, dy], "global motion")
    out.push({ x, u: f.u, v: f.v, rotation: f.rotation, dx, dy, })
  }
  out
}
