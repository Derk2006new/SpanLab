///|
pub(all) suberror SectionError {
  InvalidContour(String)
  UnsupportedAxis(String)
  InvalidDimensions(String)
  InvalidStress(String)
}

///|
/// x lies across the cross-section, y is the transverse direction in
/// the plane of the frame. The solver needs the centroidal Ixx.
#derive(FromJson, ToJson)
pub(all) struct Vertex {
  x : Double
  y : Double
}

///|
pub extend Vertex with ToJson::{to_json}

///|
pub extend Vertex with @json.FromJson::{from_json}

///|
#derive(FromJson, ToJson)
pub(all) struct Shape {
  outer : Array[Vertex]
  holes : Array[Array[Vertex]]
}

///|
pub extend Shape with ToJson::{to_json}

///|
pub extend Shape with @json.FromJson::{from_json}

///|
#derive(ToJson)
pub(all) struct Properties {
  area : Double
  cx : Double
  cy : Double
  ixx : Double
  iyy : Double
  ixy : Double
  principal_max : Double
  principal_min : Double
  major_angle : Double
  y_min : Double
  y_max : Double
  z_top : Double
  z_bottom : Double
  radius_x : Double
  radius_y : Double
  perimeter : Double
}

///|
pub extend Properties with ToJson::{to_json}

///|
fn finite(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
fn cross(a : Vertex, b : Vertex, p : Vertex) -> Double {
  (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x)
}

///|
fn in_box(a : Vertex, b : Vertex, p : Vertex) -> Bool {
  p.x >= a.x.min(b.x) &&
  p.x <= a.x.max(b.x) &&
  p.y >= a.y.min(b.y) &&
  p.y <= a.y.max(b.y)
}

///|
fn crosses(a : Vertex, b : Vertex, c : Vertex, d : Vertex) -> Bool {
  let ab_c = cross(a, b, c)
  let ab_d = cross(a, b, d)
  let cd_a = cross(c, d, a)
  let cd_b = cross(c, d, b)
  if (ab_c == 0.0 && in_box(a, b, c)) ||
    (ab_d == 0.0 && in_box(a, b, d)) ||
    (cd_a == 0.0 && in_box(c, d, a)) ||
    (cd_b == 0.0 && in_box(c, d, b)) {
    return true
  }
  ((ab_c < 0.0 && ab_d > 0.0) || (ab_c > 0.0 && ab_d < 0.0)) &&
  ((cd_a < 0.0 && cd_b > 0.0) || (cd_a > 0.0 && cd_b < 0.0))
}

///|
fn same(a : Vertex, b : Vertex) -> Bool {
  a.x == b.x && a.y == b.y
}

///|
fn contour(input : Array[Vertex]) -> Array[Vertex] raise Error {
  let v = input.copy()
  if v.length() >= 2 && same(v[0], v[v.length() - 1]) {
    ignore(v.pop())
  }
  let n = v.length()
  guard n >= 3 else {
    raise InvalidContour("a ring needs three distinct corners")
  }
  for i in 0..<n {
    let a = v[i]
    let b = v[(i + 1) % n]
    let c = v[(i + 2) % n]
    guard finite(a.x) && finite(a.y) && !same(a, b) else {
      raise InvalidContour("repeated corner or nonfinite coordinate")
    }
    let turn = cross(a, b, c)
    guard finite(turn) else {
      raise InvalidContour("coordinate range too large")
    }
    if turn == 0.0 &&
      (a.x - b.x) * (c.x - b.x) + (a.y - b.y) * (c.y - b.y) >= 0.0 {
      raise InvalidContour("an edge doubles back on itself")
    }
    for j in (i + 2)..<n {
      if i == 0 && j == n - 1 {
        continue
      }
      guard !crosses(a, b, v[j], v[(j + 1) % n]) else {
        raise InvalidContour("self intersection at edges \{i} and \{j}")
      }
    }
  }
  v
}

///|
/// Called only for disjoint rings. A horizontal half-ray counts every
/// vertex once, even on a horizontal run of adjacent edges.
fn inside(r : Array[Vertex], p : Vertex) -> Bool {
  let mut odd = false
  for i in 0..<r.length() {
    let a = r[i]
    let b = r[(i + 1) % r.length()]
    if (a.y > p.y) != (b.y > p.y) {
      if (cross(a, b, p) > 0.0) == (b.y > a.y) {
        odd = !odd
      }
    }
  }
  odd
}

///|
fn disjoint(a : Array[Vertex], b : Array[Vertex]) -> Unit raise Error {
  for i in 0..<a.length() {
    for j in 0..<b.length() {
      guard !crosses(
        a[i],
        a[(i + 1) % a.length()],
        b[j],
        b[(j + 1) % b.length()],
      ) else {
        raise InvalidContour("crossing or touching contours")
      }
    }
  }
}

///|
fn Shape::rings(self : Shape) -> Array[Array[Vertex]] raise Error {
  let mut total = self.outer.length()
  for hole in self.holes {
    total += hole.length()
  }
  guard total <= 2048 && self.holes.length() <= 128 else {
    raise InvalidContour("limit is 2048 vertices and 128 holes")
  }
  let outer = contour(self.outer)
  let all = [outer]
  for raw in self.holes {
    let hole = contour(raw)
    disjoint(outer, hole)
    guard inside(outer, hole[0]) else {
      raise InvalidContour("hole outside outer ring")
    }
    for k in 1..<all.length() {
      let other = all[k]
      disjoint(other, hole)
      guard !inside(other, hole[0]) && !inside(hole, other[0]) else {
        raise InvalidContour("nested or overlapping holes")
      }
    }
    all.push(hole)
  }
  all
}

///|
priv struct Sums {
  value : Array[Double]
  correction : Array[Double]
}

///|
fn sums() -> Sums {
  { value: Array::make(7, 0.0), correction: Array::make(7, 0.0), }
}

///|
fn Sums::add(self : Sums, k : Int32, v : Double) -> Unit {
  let y = v - self.correction[k]
  let t = self.value[k] + y
  self.correction[k] = t - self.value[k] - y
  self.value[k] = t
}

///|
/// Integrate x, y, x², y² and xy over signed origin-edge triangles.
/// Normalize each ring orientation before subtracting holes.
fn integrate(
  rings : Array[Array[Vertex]],
  ox : Double,
  oy : Double,
) -> Array[Double] raise Error {
  let acc = sums()
  for j in 0..<rings.length() {
    let r = rings[j]
    let integrals = sums()
    for i in 0..<r.length() {
      let a = r[i]
      let b = r[(i + 1) % r.length()]
      let x = a.x - ox
      let y = a.y - oy
      let u = b.x - ox
      let v = b.y - oy
      let w = x * v - u * y
      integrals.add(0, w / 2.0)
      integrals.add(1, w * (x + u) / 6.0)
      integrals.add(2, w * (y + v) / 6.0)
      integrals.add(3, w * (y * y + y * v + v * v) / 12.0)
      integrals.add(4, w * (x * x + x * u + u * u) / 12.0)
      integrals.add(5, w * (2.0 * x * y + x * v + u * y + 2.0 * u * v) / 24.0)
      acc.add(6, @math.hypot(x - u, y - v))
    }
    let a = integrals.value[0]
    guard finite(a) && a != 0.0 else {
      raise InvalidContour("zero or unrepresentable area")
    }
    let sign = if (a > 0.0) == (j == 0) { 1.0 } else { -1.0 }
    for i in 0..<6 {
      acc.add(i, sign * integrals.value[i])
    }
  }
  for v in acc.value {
    guard finite(v) else { raise InvalidContour("polygon integral overflow") }
  }
  acc.value
}

///|
fn properties(
  area : Double,
  cx : Double,
  cy : Double,
  ixx : Double,
  iyy : Double,
  ixy : Double,
  y_min : Double,
  y_max : Double,
  perimeter : Double,
) -> Properties raise Error {
  let mean = 0.5 * ixx + 0.5 * iyy
  let half = @math.hypot((ixx - iyy) * 0.5, ixy)
  let upper = mean + half
  let lower = mean - half
  let z_top = ixx / (y_max - cy)
  let z_bottom = ixx / (cy - y_min)
  let radius_x = (ixx / area).sqrt()
  let radius_y = (iyy / area).sqrt()
  for
    x in [
      area, ixx, iyy, upper, lower, z_top, z_bottom, radius_x, radius_y, perimeter,
    ] {
    guard finite(x) && x > 0.0 else {
      raise InvalidDimensions("unresolved centroid or degenerate section")
    }
  }
  let angle = if half <= mean * 1.0e-14 {
    0.0
  } else {
    @math.atan2(-2.0 * ixy, ixx - iyy) * 0.5
  }
  {
    area,
    cx,
    cy,
    ixx,
    iyy,
    ixy,
    principal_max: upper,
    principal_min: lower,
    major_angle: angle,
    y_min,
    y_max,
    z_top,
    z_bottom,
    radius_x,
    radius_y,
    perimeter,
  }
}

///|
/// Compute first moments near a real corner, then integrate again around
/// the centroid to avoid subtracting two large parallel-axis terms.
pub fn Shape::properties(self : Shape) -> Properties raise Error {
  let rings = self.rings()
  let origin = rings[0][0]
  let first = integrate(rings, origin.x, origin.y)
  let area = first[0]
  guard area > 0.0 else { raise InvalidContour("nonpositive net area") }
  let cx = origin.x + first[1] / area
  let cy = origin.y + first[2] / area
  let second = integrate(rings, cx, cy)
  let mut bottom = origin.y
  let mut top = origin.y
  for p in rings[0] {
    bottom = bottom.min(p.y)
    top = top.max(p.y)
  }
  properties(
    area,
    cx,
    cy,
    second[3],
    second[4],
    second[5],
    bottom,
    top,
    second[6],
  )
}
