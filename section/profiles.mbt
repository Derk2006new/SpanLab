///|
fn size_ok(x : Double) -> Bool {
  finite(x) && x > 0.0
}

///|
fn ring(
  w : Double,
  h : Double,
  left : Double,
  bottom : Double,
) -> Array[Vertex] {
  [
    { x: left, y: bottom, },
    { x: left + w, y: bottom, },
    { x: left + w, y: bottom + h, },
    { x: left, y: bottom + h, },
  ]
}

///|
pub fn rectangle(width : Double, height : Double) -> Shape raise Error {
  guard size_ok(width) && size_ok(height) else {
    raise InvalidDimensions("rectangle needs positive width and height")
  }
  { outer: ring(width, height, 0.0, 0.0), holes: [], }
}

///|
/// Rectangular hollow section with independent flange and web thickness.
/// Corners are square. Manufactured corner radii are not implicit.
pub fn box_section(
  width : Double,
  height : Double,
  web : Double,
  flange : Double,
) -> Shape raise Error {
  let outer = rectangle(width, height)
  guard size_ok(web) &&
    size_ok(flange) &&
    width > 2.0 * web &&
    height > 2.0 * flange else {
    raise InvalidDimensions("empty or inverted hollow section")
  }
  let hole = ring(width - 2.0 * web, height - 2.0 * flange, web, flange)
  { outer: outer.outer, holes: [hole], }
}

///|
pub fn i_section(
  height : Double,
  web : Double,
  top_width : Double,
  top_thickness : Double,
  bottom_width : Double,
  bottom_thickness : Double,
) -> Shape raise Error {
  for
    x in [height, web, top_width, top_thickness, bottom_width, bottom_thickness] {
    guard size_ok(x) else {
      raise InvalidDimensions("I section requires positive dimensions")
    }
  }
  guard top_thickness + bottom_thickness < height &&
    web < top_width &&
    web < bottom_width else {
    raise InvalidDimensions("I section web or flange conflict")
  }
  let t = top_width * 0.5
  let b = bottom_width * 0.5
  let w = web * 0.5
  let k = height - top_thickness
  let h = bottom_thickness
  {
    outer: [
      { x: -b, y: 0.0, },
      { x: b, y: 0.0, },
      { x: b, y: h, },
      { x: w, y: h, },
      { x: w, y: k, },
      { x: t, y: k, },
      { x: t, y: height, },
      { x: -t, y: height, },
      { x: -t, y: k, },
      { x: -w, y: k, },
      { x: -w, y: h, },
      { x: -b, y: h, },
    ],
    holes: [],
  }
}

///|
/// Exact concentric annulus using factored differences of squares.
pub fn circular(
  diameter : Double,
  bore~ : Double = 0.0,
) -> Properties raise Error {
  guard size_ok(diameter) && bore >= 0.0 && bore < diameter else {
    raise InvalidDimensions("invalid circle or bore diameter")
  }
  let pi = 3.141592653589793
  let area = pi * 0.25 * (diameter - bore) * (diameter + bore)
  let moment = area * (diameter * diameter + bore * bore) / 16.0
  properties(
    area,
    0.0,
    0.0,
    moment,
    moment,
    0.0,
    -diameter * 0.5,
    diameter * 0.5,
    pi * (diameter + bore),
  )
}

///|
/// Rigid rotation in the cross-sectional plane about an explicit origin.
/// The resulting shape retains its exterior and all holes.
pub fn Shape::rotate(
  self : Shape,
  angle : Double,
  about~ : Vertex = { x: 0.0, y: 0.0, },
) -> Shape raise Error {
  guard finite(angle) && finite(about.x) && finite(about.y) else {
    raise InvalidDimensions("invalid section rotation")
  }
  let c = @math.cos(angle)
  let s = @math.sin(angle)
  let turn = fn(p : Vertex) -> Vertex {
    let x = p.x - about.x
    let y = p.y - about.y
    { x: about.x + c * x - s * y, y: about.y + s * x + c * y, }
  }
  { outer: self.outer.map(turn), holes: self.holes.map(h => h.map(turn)), }
}

///|
/// Reject coupled bending instead of assigning Ixx to a model unable to
/// represent curvature out of its plane. Axial bars need only the area.
pub fn Properties::apply_to(
  self : Properties,
  bar : @frame.Member,
) -> @frame.Member raise Error {
  guard bar.truss ||
    self.ixy.abs() <= 1.0e-10 * self.ixx.sqrt() * self.iyy.sqrt() else {
    raise UnsupportedAxis(
      "section needs a principal bending axis; rotate the geometry before assignment",
    )
  }
  { ..bar, area: self.area, inertia: if bar.truss { 0.0 } else { self.ixx }, }
}

///|
#derive(ToJson)
pub(all) struct FiberStress {
  top : Double
  bottom : Double
}

///|
pub extend FiberStress with ToJson::{to_json}

///|
/// Normal stress; tensile positive. The top fiber is compressed by a
/// sagging moment. The input N and M must use the length unit of the shape.
pub fn Properties::stress(
  self : Properties,
  axial : Double,
  moment : Double,
) -> FiberStress raise Error {
  guard moment == 0.0 ||
    self.ixy.abs() <= 1.0e-10 * self.ixx.sqrt() * self.iyy.sqrt() else {
    raise UnsupportedAxis("bending stress requires a principal axis")
  }
  let n = axial / self.area
  let top = n - moment / self.z_top
  let bottom = n + moment / self.z_bottom
  guard finite(top) && finite(bottom) else {
    raise InvalidStress("fiber stress overflow")
  }
  { top, bottom, }
}
