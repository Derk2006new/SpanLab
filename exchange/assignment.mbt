///|
fn valid_real(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
/// Bind properties using physical IDs, never element order. Reject unused
/// assignments to detect a stale sidecar after an external mesh was edited.
pub fn Mesh::model(
  self : Mesh,
  properties : Array[Property],
  restraints : Array[Restraint],
) -> @frame.Model raise Error {
  let by_tag : Map[Int32, Property] = Map([])
  for p in properties {
    guard !by_tag.contains(p.group) && self.groups.contains(p.group) else {
      raise Assignment("duplicate or unused line group \{p.group}")
    }
    guard p.e > 0.0 &&
      p.area > 0.0 &&
      p.density >= 0.0 &&
      p.inertia >= 0.0 &&
      (p.truss || p.inertia > 0.0) &&
      valid_real(p.e) &&
      valid_real(p.area) &&
      valid_real(p.inertia) &&
      valid_real(p.density) else {
      raise Assignment("invalid section in line group \{p.group}")
    }
    by_tag[p.group] = p
  }
  let members : Array[@frame.Member] = []
  guard self.groups.length() == self.bars.length() else {
    raise Assignment("line tags and connectivity have different lengths")
  }
  for i in 0..<self.bars.length() {
    let tag = self.groups[i]
    guard by_tag.get(tag) is Some(p) else {
      raise Assignment("missing section for group \{tag}")
    }
    let (a, b) = self.bars[i]
    members.push({
      a,
      b,
      e: p.e,
      area: p.area,
      inertia: p.inertia,
      density: p.density,
      truss: p.truss,
      release_a: false,
      release_b: false,
    })
  }
  let fixed = Array::make(3 * self.nodes.length(), false)
  for condition in restraints {
    guard self.point_groups.get(condition.group) is Some(selected) else {
      raise Assignment("unknown point group \{condition.group}")
    }
    guard condition.dx || condition.dy || condition.rz else {
      raise Assignment("restraint group has no restrained direction")
    }
    for node in selected {
      guard node >= 0 && node < self.nodes.length() else {
        raise Assignment("invalid point index")
      }
      if condition.dx {
        fixed[node * 3] = true
      }
      if condition.dy {
        fixed[node * 3 + 1] = true
      }
      if condition.rz {
        fixed[node * 3 + 2] = true
      }
    }
  }
  let supports : Array[@frame.Support] = []
  for dof in 0..<fixed.length() {
    if fixed[dof] {
      supports.push({ dof, value: 0.0, })
    }
  }
  { nodes: self.nodes.copy(), members, supports, springs: [], }
}

///|
/// Distribute a specified resultant over the point group, or apply the
/// stated force to each point when per_node is enabled.
pub fn Mesh::point_force(
  self : Mesh,
  group : Int32,
  fx : Double,
  fy : Double,
  per_node~ : Bool = false,
) -> Array[@frame.Nodal] raise Error {
  guard self.point_groups.get(group) is Some(selected) && !selected.is_empty() else {
    raise Assignment("unknown or empty point group \{group}")
  }
  guard valid_real(fx) && valid_real(fy) else {
    raise Assignment("invalid point load")
  }
  let divisor = if per_node { 1.0 } else { selected.length().to_double() }
  let out : Array[@frame.Nodal] = []
  for i in selected {
    guard i >= 0 && i < self.nodes.length() else {
      raise Assignment("invalid node index")
    }
    if fx != 0.0 {
      out.push({ dof: 3 * i, value: fx / divisor, })
    }
    if fy != 0.0 {
      out.push({ dof: 3 * i + 1, value: fy / divisor, })
    }
  }
  out
}

///|
/// Global distributed forces are given per unit of actual member length.
/// Transform them at each element so a reversed line keeps its global load.
pub fn Mesh::line_force(
  self : Mesh,
  group : Int32,
  fx : Double,
  fy : Double,
) -> Array[@frame.Line] raise Error {
  guard valid_real(fx) &&
    valid_real(fy) &&
    self.groups.length() == self.bars.length() else {
    raise Assignment("invalid load or inconsistent line tags")
  }
  let lines : Array[@frame.Line] = []
  for i in 0..<self.bars.length() {
    if self.groups[i] != group {
      continue
    }
    let (a, b) = self.bars[i]
    guard a >= 0 && b >= 0 && a < self.nodes.length() && b < self.nodes.length() else {
      raise Assignment("invalid element connectivity")
    }
    let dx = self.nodes[b].x - self.nodes[a].x
    let dy = self.nodes[b].y - self.nodes[a].y
    let length = (dx * dx + dy * dy).sqrt()
    guard length > 0.0 && valid_real(length) else {
      raise Assignment("degenerate member")
    }
    let qx = fx * (dx / length) + fy * (dy / length)
    let qy = fy * (dx / length) - fx * (dy / length)
    guard valid_real(qx) && valid_real(qy) else {
      raise Assignment("force overflow")
    }
    lines.push({
      bar: i,
      x0: 0.0,
      x1: length,
      qx0: qx,
      qx1: qx,
      qy0: qy,
      qy1: qy,
    })
  }
  guard !lines.is_empty() else {
    raise Assignment("unknown physical line group \{group}")
  }
  lines
}
