///|
fn finite(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
fn check_finite(xs : Array[Double], where_ : String) -> Unit raise FrameError {
  for x in xs {
    guard finite(x) else { raise Numerical("non-finite " + where_) }
  }
}

///|
priv struct Axis {
  span : Double
  c : Double
  s : Double
}

///|
/// Use a scaled hypotenuse so squaring the coordinates does not narrow the
/// supported exponent range. The subsequent stiffness checks use the actual
/// length, material properties and section properties together.
fn axis(model : Model, index : Int32) -> Axis raise FrameError {
  guard index >= 0 && index < model.members.length() else {
    raise InvalidModel("member index out of range: " + index.to_string())
  }
  let m = model.members[index]
  let n = model.nodes.length()
  guard m.a >= 0 && m.b >= 0 && m.a < n && m.b < n && m.a != m.b else {
    raise InvalidModel("member " + index.to_string() + " has invalid end nodes")
  }
  let dx = model.nodes[m.b].x - model.nodes[m.a].x
  let dy = model.nodes[m.b].y - model.nodes[m.a].y
  let scale = if dx.abs() > dy.abs() { dx.abs() } else { dy.abs() }
  guard finite(dx) && finite(dy) && scale > 0.0 else {
    raise InvalidModel("zero or invalid length at member " + index.to_string())
  }
  let cx = dx / scale
  let cy = dy / scale
  let hyp = (cx * cx + cy * cy).sqrt()
  let span = scale * hyp
  guard finite(span) && span > 0.0 else {
    raise Numerical("unrepresentable member length")
  }
  { span, c: cx / hyp, s: cy / hyp, }
}

///|
/// Length of member index in the original, undeformed model.
pub fn length(model : Model, index : Int32) -> Double raise Error {
  axis(model, index).span
}

///|
fn Axis::matrix(self : Axis) -> Array[Double] {
  let t = Array::make(36, 0.0)
  for offset in [0, 21] {
    t[offset] = self.c
    t[offset + 1] = self.s
    t[offset + 6] = -self.s
    t[offset + 7] = self.c
    t[offset + 14] = 1.0
  }
  t
}

///|
/// Row-major 6 by 6 coordinate map, d_local = T d_global. Global end actions
/// are obtained by multiplying local actions by its transpose.
pub fn transformation(
  model : Model,
  index : Int32,
) -> Array[Double] raise Error {
  axis(model, index).matrix()
}

///|
priv struct Element {
  bar : Member
  direction : Axis
  dofs : Array[Int32]
  ea : Double
  ei : Double
}

///|
fn element(model : Model, index : Int32) -> Element raise FrameError {
  let direction = axis(model, index)
  let m = model.members[index]
  guard finite(m.area) &&
    m.area > 0.0 &&
    finite(m.e) &&
    m.e > 0.0 &&
    finite(m.inertia) &&
    m.inertia >= 0.0 &&
    (m.truss || m.inertia > 0.0) &&
    finite(m.density) &&
    m.density >= 0.0 else {
    raise InvalidModel(
      "invalid material or section at member " + index.to_string(),
    )
  }
  let ea = m.e * m.area
  let ei = if m.truss { 0.0 } else { m.e * m.inertia }
  let l = direction.span
  guard finite(ea) && finite(ea / l) && ea / l > 0.0 else {
    raise Numerical(
      "unrepresentable axial rigidity at member " + index.to_string(),
    )
  }
  if !m.truss {
    let bend = ei / l
    guard finite(ei) &&
      finite(4.0 * bend) &&
      finite(12.0 * bend / l / l) &&
      bend / l / l > 0.0 else {
      raise Numerical(
        "unrepresentable bending rigidity at member " + index.to_string(),
      )
    }
  }
  let ia = 3 * m.a
  let ib = 3 * m.b
  { bar: m, direction, ea, ei, dofs: [ia, ia + 1, ia + 2, ib, ib + 1, ib + 2], }
}

///|
/// Flexural energy in the two end rotations relative to the chord is
/// 1/2 * (EI/L) * [ra rb] [[4 2],[2 4]] [ra rb]^T. Eliminating just one
/// rotation changes the retained diagonal to 4 - 2*2/4 = 3. Eliminating
/// both leaves exactly zero bending stiffness across the two joint nodes.
fn Element::stiffness(
  self : Element,
  condensed : Bool,
) -> Array[Double] raise FrameError {
  let k = Array::make(36, 0.0)
  let l = self.direction.span
  let a = self.ea / l
  k[0] = a
  k[3] = -a
  k[18] = -a
  k[21] = a
  let left = condensed && self.bar.release_a
  let right = condensed && self.bar.release_b
  if self.bar.truss || (left && right) {
    return k
  }
  let r = self.ei / l
  let aa = if left { 0.0 } else if right { 3.0 * r } else { 4.0 * r }
  let bb = if right { 0.0 } else if left { 3.0 * r } else { 4.0 * r }
  let ab = if left || right { 0.0 } else { 2.0 * r }
  let va = (aa + ab) / l
  let vb = (bb + ab) / l
  let vv = (va + vb) / l
  k[7] = vv
  k[10] = -vv
  k[25] = -vv
  k[28] = vv
  k[8] = va
  k[13] = va
  k[26] = -va
  k[16] = -va
  k[11] = vb
  k[31] = vb
  k[29] = -vb
  k[34] = -vb
  k[14] = aa
  k[17] = ab
  k[32] = ab
  k[35] = bb
  check_finite(k, "local stiffness")
  k
}

///|
/// Row-major local stiffness with released rows and columns set to zero.
/// Set condensed=false to obtain the full elastic beam before releases.
pub fn local_stiffness(
  model : Model,
  index : Int32,
  condensed~ : Bool = true,
) -> Array[Double] raise Error {
  element(model, index).stiffness(condensed)
}

///|
/// Compute only the upper triangle of T^T k T, mirror it at assembly.
fn Element::assemble(
  self : Element,
  out : Array[Double],
  n : Int32,
) -> Unit raise FrameError {
  let k = self.stiffness(true)
  let t = self.direction.matrix()
  let kt = Array::make(36, 0.0)
  for i in 0..<6 {
    for j in 0..<6 {
      for p in 0..<6 {
        kt[6 * i + j] += k[6 * i + p] * t[6 * p + j]
      }
    }
  }
  for i in 0..<6 {
    let row = self.dofs[i]
    for j in i..<6 {
      let col = self.dofs[j]
      let mut v = 0.0
      for p in 0..<6 {
        v += t[6 * p + i] * kt[6 * p + j]
      }
      out[n * row + col] += v
      if row != col {
        out[n * col + row] += v
      }
    }
  }
}

///|
fn Element::gather(self : Element, global : Array[Double]) -> Array[Double] {
  let c = self.direction.c
  let s = self.direction.s
  let d = Array::make(6, 0.0)
  for base in [0, 3] {
    let ux = global[self.dofs[base]]
    let uy = global[self.dofs[base + 1]]
    d[base] = c * ux + s * uy
    d[base + 1] = -s * ux + c * uy
    d[base + 2] = global[self.dofs[base + 2]]
  }
  d
}

///|
fn Element::scatter(
  self : Element,
  components : Array[Double],
  out : Array[Double],
) -> Unit {
  let c = self.direction.c
  let s = self.direction.s
  for base in [0, 3] {
    out[self.dofs[base]] += c * components[base] - s * components[base + 1]
    out[self.dofs[base + 1]] += s * components[base] + c * components[base + 1]
    out[self.dofs[base + 2]] += components[base + 2]
  }
}
