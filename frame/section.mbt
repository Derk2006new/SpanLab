///|
/// Raw moments of forces on the segment between one support and the cut,
/// about the cut. The same integrals determine both equilibrium and the
/// particular solution of the prismatic member's displacement equation.
priv struct CutLoads {
  mut x0 : Double
  mut x1 : Double
  mut y0 : Double
  mut y1 : Double
  mut y2 : Double
  mut y3 : Double
}

///|
fn CutLoads::point(
  self : CutLoads,
  r : Double,
  fx : Double,
  fy : Double,
) -> Unit {
  self.x0 += fx
  self.x1 += fx * r
  self.y0 += fy
  self.y1 += fy * r
  self.y2 += fy * r * r
  self.y3 += fy * r * r * r
}

///|
/// Over [a,a+h], parameterize z = a + h t by distance from the cut.
/// Integral of (z-a)^k q dz is h^(k+1) (q0+(k+1)q1)/((k+1)(k+2)).
/// Shift moments by the binomial formula without differencing distant powers.
fn CutLoads::interval(
  self : CutLoads,
  a : Double,
  h : Double,
  x0 : Double,
  x1 : Double,
  y0 : Double,
  y1 : Double,
) -> Unit {
  let fx = h * (x0 * 0.5 + x1 * 0.5)
  let fy = h * (y0 * 0.5 + y1 * 0.5)
  let fy1 = (y0 / 6.0 + y1 / 3.0) * h * h
  let fy2 = (y0 / 12.0 + y1 / 4.0) * h * h * h
  let fy3 = (y0 / 20.0 + y1 / 5.0) * h * h * h * h
  self.x0 += fx
  self.x1 += fx * a + (x0 / 6.0 + x1 / 3.0) * h * h
  self.y0 += fy
  self.y1 += fy * a + fy1
  self.y2 += (fy * a + 2.0 * fy1) * a + fy2
  self.y3 += ((fy * a + 3.0 * fy1) * a + 3.0 * fy2) * a + fy3
}

///|
fn Line::intensity(self : Line, x : Double) -> (Double, Double) {
  let t = (x - self.x0) / (self.x1 - self.x0)
  let u = 1.0 - t
  (self.qx0 * u + self.qx1 * t, self.qy0 * u + self.qy1 * t)
}

///|
/// For the right half use end b as origin and rotate both local axes by
/// 180 degrees. This keeps the antiderivatives short and avoids catastrophic
/// cancellation at a clamp next to a heavily loaded span.
fn CutLoads::add_line_segment(
  self : CutLoads,
  q : Line,
  x : Double,
  from_b : Bool,
) -> Unit {
  if from_b {
    let near = x.max(q.x0)
    if near < q.x1 {
      let (qx, qy) = q.intensity(near)
      self.interval(near - x, q.x1 - near, -qx, -q.qx1, -qy, -q.qy1)
    }
  } else {
    let near = x.min(q.x1)
    if near > q.x0 {
      let (qx, qy) = q.intensity(near)
      self.interval(x - near, near - q.x0, qx, q.qx0, qy, q.qy0)
    }
  }
}

///|
priv struct Field {
  el : Element
  d : Array[Double]
  f : Array[Double]
  points : Array[Point]
  lines : Array[Line]
  strain : Double
}

///|
fn field(
  model : Model,
  load : Load,
  solved : Solution,
  index : Int32,
) -> Field raise FrameError {
  let el = element(model, index)
  guard solved.ends.length() == model.members.length() &&
    solved.local_displacements.length() == model.members.length() &&
    solved.ends[index].length() == 6 &&
    solved.local_displacements[index].length() == 6 else {
    raise InvalidStation(
      "solution dimensions do not match the requested member",
    )
  }
  let points = []
  let lines = []
  let mut strain = 0.0
  for p in load.points {
    if p.bar == index {
      check_point(el, p)
      points.push(p)
    }
  }
  for q in load.lines {
    if q.bar == index {
      check_line(el, q)
      lines.push(q)
    }
  }
  for e in load.strains {
    if e.bar == index {
      strain += e.value
    }
  }
  guard finite(strain) else { raise InvalidLoad("invalid imposed strain") }
  {
    el,
    d: solved.local_displacements[index],
    f: solved.ends[index],
    points,
    lines,
    strain,
  }
}

///|
fn Field::at(
  self : Field,
  x : Double,
  right : Bool,
) -> Section raise FrameError {
  let l = self.el.direction.span
  guard finite(x) && x >= 0.0 && x <= l else {
    raise InvalidStation("section distance lies outside [0, member length]")
  }
  let from_b = x > l * 0.5
  let base = if from_b { 3 } else { 0 }
  let dir = if from_b { -1.0 } else { 1.0 }
  let t = if from_b { l - x } else { x }
  let q : CutLoads = { x0: 0.0, x1: 0.0, y0: 0.0, y1: 0.0, y2: 0.0, y3: 0.0, }
  for p in self.points {
    let in_left = p.x < x || (p.x == x && right)
    if in_left != from_b {
      q.point((x - p.x) * dir, dir * p.px, dir * p.py)
    }
  }
  for line in self.lines {
    q.add_line_segment(line, x, from_b)
  }
  let fx = dir * self.f[base]
  let fy = dir * self.f[base + 1]
  let m0 = self.f[base + 2]
  let axial = -fx - q.x0
  let shear = fy + q.y0
  let moment = dir * (-m0 + fy * t + q.y1)
  let u = self.d[base] + dir * (self.strain * t - (fx * t + q.x1) / self.el.ea)
  let mut rotation = self.d[base + 2]
  let mut v = self.d[base + 1] + dir * rotation * t
  if !self.el.bar.truss {
    // Integrate M/EI once for rotation and twice for transverse displacement.
    rotation += ((fy * t * 0.5 - m0) * t + q.y2 * 0.5) / self.el.ei
    v += dir * ((fy * t / 6.0 - m0 * 0.5) * t * t + q.y3 / 6.0) / self.el.ei
  }
  check_finite([axial, shear, moment, u, v, rotation], "section result")
  { axial, shear, moment, u, v, rotation, }
}

///|
/// Evaluate a cut at dimensional coordinate x. Loads applied exactly at
/// the cut are included on the right limit. Use the same model and load
/// snapshots that produced the solution. The local rotation on a truss
/// is its chord rotation.
pub fn section(
  model : Model,
  load : Load,
  solved : Solution,
  index : Int32,
  x : Double,
  right~ : Bool = true,
) -> Section raise Error {
  field(model, load, solved, index).at(x, right)
}

///|
/// Evaluate multiple cuts without re-indexing the load case. Requested
/// stations may repeat and are returned in the caller's original order.
pub fn sections(
  model : Model,
  load : Load,
  solved : Solution,
  index : Int32,
  stations : Array[Double],
  right~ : Bool = true,
) -> Array[Section] raise Error {
  let row = field(model, load, solved, index)
  let out = []
  for x in stations {
    out.push(row.at(x, right))
  }
  out
}
