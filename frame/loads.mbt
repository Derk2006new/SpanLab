///|
fn load_element(
  elements : Array[Element],
  index : Int32,
) -> Element raise FrameError {
  guard index >= 0 && index < elements.length() else {
    raise InvalidLoad("load member index out of range: " + index.to_string())
  }
  elements[index]
}

///|
fn check_point(el : Element, p : Point) -> Unit raise FrameError {
  guard finite(p.x) &&
    p.x >= 0.0 &&
    p.x <= el.direction.span &&
    finite(p.px) &&
    finite(p.py) else {
    raise InvalidLoad(
      "invalid point force or station at member " + p.bar.to_string(),
    )
  }
  guard !el.bar.truss || p.py == 0.0 else {
    raise InvalidLoad(
      "transverse point load on truss member " + p.bar.to_string(),
    )
  }
}

///|
fn check_line(el : Element, q : Line) -> Unit raise FrameError {
  guard finite(q.x0) &&
    finite(q.x1) &&
    q.x0 >= 0.0 &&
    q.x0 < q.x1 &&
    q.x1 <= el.direction.span &&
    finite(q.qx0) &&
    finite(q.qx1) &&
    finite(q.qy0) &&
    finite(q.qy1) else {
    raise InvalidLoad(
      "invalid line force or interval at member " + q.bar.to_string(),
    )
  }
  guard !el.bar.truss || (q.qy0 == 0.0 && q.qy1 == 0.0) else {
    raise InvalidLoad(
      "transverse line load on truss member " + q.bar.to_string(),
    )
  }
}

///|
/// A point load does virtual work against the linear axial field and the
/// cubic Hermite bending field. The factored basis gives exact zeros at
/// both ends and avoids cancellation for stations near end b.
fn add_point(
  f : Array[Double],
  length : Double,
  x : Double,
  px : Double,
  py : Double,
) -> Unit {
  let t = x / length
  let u = (length - x) / length
  f[0] += px * u
  f[3] += px * t
  f[1] += py * (1.0 + 2.0 * t) * u * u
  f[2] += py * x * u * u
  f[4] += py * (1.0 + 2.0 * u) * t * t
  f[5] -= py * (length - x) * t * t
}

///|
/// Three-point Gauss integration is exact for the degree-four product
/// of shape function and affine line load, also on a partial interval.
fn add_line(f : Array[Double], length : Double, q : Line) -> Unit {
  let dx = q.x1 - q.x0
  for j in 0..<3 {
    let t = match j {
      0 => 0.11270166537925831
      1 => 0.5
      _ => 0.8872983346207417
    }
    let w = (if j == 1 { 4.0 / 9.0 } else { 5.0 / 18.0 }) * dx
    let u = 1.0 - t
    let x = q.x0 + dx * t
    add_point(
      f,
      length,
      x,
      w * (q.qx0 * u + q.qx1 * t),
      w * (q.qy0 * u + q.qy1 * t),
    )
  }
}

///|
/// Consistent forces before hinge condensation. Store one short vector per
/// member; assembling a train of moving forces never scans all loads for
/// each member.
fn System::member_loads(
  self : System,
  load : Load,
) -> Array[Array[Double]] raise FrameError {
  let result = Array::makei(self.elements.length(), _ => Array::make(6, 0.0))
  for p in load.points {
    let el = load_element(self.elements, p.bar)
    check_point(el, p)
    add_point(result[p.bar], el.direction.span, p.x, p.px, p.py)
  }
  for q in load.lines {
    let el = load_element(self.elements, q.bar)
    check_line(el, q)
    add_line(result[q.bar], el.direction.span, q)
  }
  for strain in load.strains {
    let el = load_element(self.elements, strain.bar)
    guard finite(strain.value) else {
      raise InvalidLoad("invalid imposed strain")
    }
    let compression = el.ea * strain.value
    result[strain.bar][0] -= compression
    result[strain.bar][3] += compression
  }
  for f in result {
    check_finite(f, "equivalent nodal loads")
  }
  result
}

///|
/// Apply f_retained - K_rh K_hh^-1 f_h. For two hinges the chord
/// rotation contributes to the work of both eliminated end moments.
fn Element::condense(self : Element, f : Array[Double]) -> Array[Double] {
  let a = self.bar.release_a
  let b = self.bar.release_b
  if self.bar.truss || (!a && !b) {
    return f
  }
  let g = f.copy()
  let change = if a && b {
    (f[2] + f[5]) / self.direction.span
  } else if a {
    1.5 * f[2] / self.direction.span
  } else {
    1.5 * f[5] / self.direction.span
  }
  g[1] -= change
  g[4] += change
  g[2] = if a { 0.0 } else { f[2] - 0.5 * f[5] }
  g[5] = if b { 0.0 } else { f[5] - 0.5 * f[2] }
  g
}

///|
fn System::node_loads(
  self : System,
  load : Load,
) -> Array[Double] raise FrameError {
  let f = Array::make(self.prescribed.length(), 0.0)
  for item in load.nodal {
    let i = item.dof
    guard i >= 0 && i < f.length() && finite(item.value) else {
      raise InvalidLoad("invalid nodal load or DOF")
    }
    f[i] += item.value
  }
  check_finite(f, "summed nodal load")
  for i, unused in self.inactive {
    guard !unused || f[i] == 0.0 else {
      raise InvalidLoad("moment on disconnected rotation at " + dof_name(i))
    }
  }
  f
}

///|
/// Global equivalent applied loads after condensation, including reactions
/// from free strains in fixed-end form. Prescribed support motions are
/// accounted for separately by solve().
pub fn System::equivalent_load(
  self : System,
  load : Load,
) -> Array[Double] raise Error {
  let f = self.node_loads(load)
  let vectors = self.member_loads(load)
  for i, el in self.elements {
    el.scatter(el.condense(vectors[i]), f)
  }
  check_finite(f, "global equivalent load")
  f
}
