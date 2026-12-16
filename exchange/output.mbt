///|
fn write_names(
  out : StringBuilder,
  names : Map[Int32, String],
  dim : Int32,
) -> Unit raise Error {
  let keys = names.keys().collect()
  keys.sort()
  for tag in keys {
    let name = names[tag]
    guard !name.contains("\n") && !name.contains("\r") && !name.contains("\"") else {
      raise ExportError("invalid physical name")
    }
    out.write_string("\{dim} \{tag} \"\{name}\"\n")
  }
}

///|
fn block_header(
  out : StringBuilder,
  kind : String,
  title : String,
  count : Int32,
  width : Int32,
) -> Unit {
  out.write_string(
    "$" + kind + "\n1\n\"" + title + "\"\n1\n0.0\n3\n0\n\{width}\n\{count}\n",
  )
}

///|
fn write_nodal(
  out : StringBuilder,
  mesh : Mesh,
  title : String,
  field : Array[Double],
  rotation : Bool,
) -> Unit raise Error {
  guard field.length() == mesh.nodes.length() * 3 else {
    raise ExportError("node field size mismatch")
  }
  let width = if rotation { 1 } else { 3 }
  block_header(out, "NodeData", title, mesh.nodes.length(), width)
  for i in 0..<mesh.ids.length() {
    let fx = field[3 * i]
    let fy = field[3 * i + 1]
    let rz = field[3 * i + 2]
    guard valid_real(fx) && valid_real(fy) && valid_real(rz) else {
      raise ExportError("non-finite result at node \{i}")
    }
    if rotation {
      out.write_string("\{mesh.ids[i]} \{rz}\n")
    } else {
      out.write_string("\{mesh.ids[i]} \{fx} \{fy} 0\n")
    }
  }
  out.write_string("$EndNodeData\n")
}

///|
/// Write a complete MSH, including optional solver fields. Rotations and
/// moments are separate scalars rather than a fictitious z displacement.
pub fn Mesh::write_msh(
  self : Mesh,
  result? : @frame.Solution,
) -> String raise Error {
  guard self.ids.length() == self.nodes.length() &&
    self.elements.length() == self.bars.length() &&
    self.groups.length() == self.bars.length() &&
    self.entities.length() == self.bars.length() else {
    raise ExportError("inconsistent mesh metadata")
  }
  let out = StringBuilder()
  out.write_string("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
  let n_names = self.point_names.length() + self.line_names.length()
  if n_names > 0 {
    out.write_string("$PhysicalNames\n\{n_names}\n")
    write_names(out, self.point_names, 0)
    write_names(out, self.line_names, 1)
    out.write_string("$EndPhysicalNames\n")
  }
  out.write_string("$Nodes\n\{self.nodes.length()}\n")
  for i in 0..<self.nodes.length() {
    let p = self.nodes[i]
    guard valid_real(p.x) && valid_real(p.y) else {
      raise ExportError("invalid mesh coordinate")
    }
    out.write_string("\{self.ids[i]} \{p.x} \{p.y} 0\n")
  }
  let tags = self.point_groups.keys().collect()
  tags.sort()
  let mut count = self.elements.length()
  for g in tags {
    count += self.point_groups[g].length()
  }
  out.write_string("$EndNodes\n$Elements\n\{count}\n")
  let seen : Map[Int32, Bool] = Map([])
  for id in self.elements {
    guard id > 0 && !seen.contains(id) else {
      raise ExportError("invalid line identifier")
    }
    seen[id] = true
  }
  let mut point_id = 1
  for tag in tags {
    for i in self.point_groups[tag] {
      while seen.contains(point_id) {
        point_id += 1
      }
      guard i >= 0 && i < self.ids.length() else {
        raise ExportError("invalid point index")
      }
      out.write_string("\{point_id} 15 2 \{tag} \{point_id} \{self.ids[i]}\n")
      point_id += 1
    }
  }
  for i in 0..<self.bars.length() {
    let (a, b) = self.bars[i]
    guard a >= 0 && b >= 0 && a < self.ids.length() && b < self.ids.length() else {
      raise ExportError("invalid connectivity")
    }
    out.write_string(
      "\{self.elements[i]} 1 2 \{self.groups[i]} \{self.entities[i]} \{self.ids[a]} \{self.ids[b]}\n",
    )
  }
  out.write_string("$EndElements\n")
  if result is Some(s) {
    write_nodal(out, self, "Displacement", s.displacements, false)
    write_nodal(out, self, "Rotation", s.displacements, true)
    write_nodal(out, self, "Reaction", s.reactions, false)
    write_nodal(out, self, "Reaction moment", s.reactions, true)
    guard s.ends.length() == self.elements.length() else {
      raise ExportError("end force count mismatch")
    }
    for component in 0..<6 {
      let titles = [
        "Local Fx A", "Local Fy A", "Local M A", "Local Fx B", "Local Fy B", "Local M B",
      ]
      block_header(out, "ElementData", titles[component], s.ends.length(), 1)
      for i in 0..<s.ends.length() {
        guard s.ends[i].length() == 6 && valid_real(s.ends[i][component]) else {
          raise ExportError("invalid member force")
        }
        out.write_string("\{self.elements[i]} \{s.ends[i][component]}\n")
      }
      out.write_string("$EndElementData\n")
    }
  }
  out.to_string()
}
