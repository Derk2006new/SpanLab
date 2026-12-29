///|
pub(all) suberror MeshError {
  BadMesh(String)
  Assignment(String)
  ExportError(String)
}

///|
/// The original external identifiers survive a trip through the solver.
/// groups[i] is the physical line group of model.members[i].
pub(all) struct Mesh {
  nodes : Array[@frame.Node]
  ids : Array[Int32]
  bars : Array[(Int32, Int32)]
  elements : Array[Int32]
  groups : Array[Int32]
  entities : Array[Int32]
  point_groups : Map[Int32, Array[Int32]]
  point_names : Map[Int32, String]
  line_names : Map[Int32, String]
}

///|
/// One section per physical line group. End releases are assigned separately
/// so that subdividing a physical curve does not turn every node into a pin.
#derive(FromJson, ToJson)
pub(all) struct Property {
  group : Int32
  e : Double
  area : Double
  inertia : Double
  density : Double
  truss : Bool
}

///|
pub extend Property with ToJson::{to_json}

///|
pub extend Property with @json.FromJson::{from_json}

///|
#derive(FromJson, ToJson)
pub(all) struct Restraint {
  group : Int32
  dx : Bool
  dy : Bool
  rz : Bool
}

///|
pub extend Restraint with ToJson::{to_json}

///|
pub extend Restraint with @json.FromJson::{from_json}

///|
priv struct Reader {
  lines : Array[String]
  mut cursor : Int32
}

///|
fn Reader::read(r : Reader) -> String raise Error {
  guard r.cursor < r.lines.length() else {
    raise BadMesh("unexpected end of mesh")
  }
  let value = r.lines[r.cursor]
  r.cursor += 1
  value
}

///|
fn Reader::expect(r : Reader, tag : String) -> Unit raise Error {
  let v = r.read()
  guard v == tag else { raise BadMesh("expected \{tag}, got \{v}") }
}

///|
fn tokens(line : String) -> Array[String] {
  let out = []
  for item in line.replace_all(old="\t", new=" ").split(" ") {
    if !item.is_empty() {
      out.push(item.to_owned())
    }
  }
  out
}

///|
fn Reader::fields(r : Reader, count : Int32) -> Array[String] raise Error {
  let parts = tokens(r.read())
  guard parts.length() == count else {
    raise BadMesh("expected \{count} fields at record \{r.cursor}")
  }
  parts
}

///|
fn positive(s : String, zero~ : Bool = false) -> Int32 raise Error {
  let mut v = 0
  guard !s.is_empty() else { raise BadMesh("empty integer") }
  for ch in s {
    let digit = ch.to_int() - 48
    guard digit >= 0 && digit < 10 && v <= (2147483647 - digit) / 10 else {
      raise BadMesh("invalid non-negative integer \{s}")
    }
    v = v * 10 + digit
  }
  guard zero || v > 0 else { raise BadMesh("positive integer expected") }
  v
}

///|
fn decimal(s : String) -> Double raise Error {
  let v = @json.parse(s) catch { _ => raise BadMesh("invalid coordinate \{s}") }
  guard v is Number(x, ..) && !x.is_nan() && !x.is_inf() else {
    raise BadMesh("coordinate must be finite")
  }
  x
}

///|
fn Reader::count(r : Reader, high : Int32) -> Int32 raise Error {
  let value = positive(r.read(), zero=true)
  guard value <= high else { raise BadMesh("section exceeds \{high} records") }
  value
}

///|
fn read_names(r : Reader, mesh : Mesh) -> Unit raise Error {
  let count = r.count(4096)
  for _ in 0..<count {
    let row = r.read()
    guard row.split_once("\"") is Some((prefix, tail)) else {
      raise BadMesh("quoted physical name missing")
    }
    let head = tokens(prefix.to_owned())
    guard head.length() == 2 else {
      raise BadMesh("invalid physical name header")
    }
    let dim = positive(head[0], zero=true)
    let id = positive(head[1])
    let map = match dim {
      0 => mesh.point_names
      1 => mesh.line_names
      _ => raise BadMesh("only point and line groups are supported")
    }
    guard !map.contains(id) &&
      tail.strip_suffix("\"") is Some(value) &&
      !value.contains("\"") else {
      raise BadMesh("duplicate group or malformed physical name")
    }
    map[id] = value.to_owned()
  }
  r.expect("$EndPhysicalNames")
}

///|
fn read_nodes(
  r : Reader,
  mesh : Mesh,
  labels : Map[Int32, Int32],
  scale : Double,
) -> Unit raise Error {
  let n = r.count(512)
  guard n > 1 else { raise BadMesh("mesh needs at least two nodes") }
  for i in 0..<n {
    let fields = r.fields(4)
    let id = positive(fields[0])
    guard !labels.contains(id) else { raise BadMesh("duplicate node id \{id}") }
    let x = decimal(fields[1]) * scale
    let y = decimal(fields[2]) * scale
    let z = decimal(fields[3])
    guard z == 0.0 && !x.is_inf() && !y.is_inf() else {
      raise BadMesh("expected a finite mesh in the XY plane")
    }
    mesh.ids.push(id)
    mesh.nodes.push({ x, y, })
    labels[id] = i
  }
  r.expect("$EndNodes")
}

///|
fn lookup(labels : Map[Int32, Int32], raw : String) -> Int32 raise Error {
  let k = positive(raw)
  guard labels.get(k) is Some(i) else { raise BadMesh("unknown node \{k}") }
  i
}

///|
fn read_elements(
  r : Reader,
  mesh : Mesh,
  labels : Map[Int32, Int32],
) -> Unit raise Error {
  let count = r.count(8192)
  let seen : Map[Int32, Bool] = Map([])
  for _ in 0..<count {
    let row = tokens(r.read())
    guard row.length() >= 4 else { raise BadMesh("short element header") }
    let id = positive(row[0])
    guard !seen.contains(id) else {
      raise BadMesh("duplicate element id \{id}")
    }
    seen[id] = true
    let kind = positive(row[1])
    let nt = positive(row[2], zero=true)
    let nn = match kind {
      1 => 2
      15 => 1
      _ =>
        raise BadMesh(
          "element \{id}: only first-order lines and points are accepted",
        )
    }
    guard nt <= 2 && row.length() == 3 + nt + nn else {
      raise BadMesh(
        "unexpected node count or unsupported partition tags at \{id}",
      )
    }
    let tag = if nt > 0 { positive(row[3], zero=true) } else { 0 }
    let entity = if nt > 1 { positive(row[4], zero=true) } else { 0 }
    let a = lookup(labels, row[3 + nt])
    if kind == 15 {
      let group = mesh.point_groups.get_or_init(tag, fn() { [] })
      if !group.contains(a) {
        group.push(a)
      }
    } else {
      let b = lookup(labels, row[4 + nt])
      guard a != b && mesh.bars.length() < 4096 else {
        raise BadMesh("collapsed line or too many line elements")
      }
      mesh.bars.push((a, b))
      mesh.elements.push(id)
      mesh.groups.push(tag)
      mesh.entities.push(entity)
    }
  }
  guard mesh.bars.length() > 0 else { raise BadMesh("no line elements") }
  r.expect("$EndElements")
}

///|
/// Gmsh ASCII MSH 2.2. Later result sets may be discarded explicitly on
/// re-import; unrecognized geometry or higher-dimensional cells always fail.
pub fn read_msh(
  text : String,
  length_scale~ : Double = 1.0,
  discard_results~ : Bool = false,
) -> Mesh raise Error {
  guard length_scale > 0.0 && !length_scale.is_inf() && text.length() <= 8388608 else {
    raise BadMesh("invalid length scale or input exceeds 8M code units")
  }
  let lines = []
  for raw in text.split("\n") {
    let line = raw.trim()
    if !line.is_empty() {
      guard lines.length() < 65536 && line.length() <= 8192 else {
        raise BadMesh("mesh text record limit exceeded")
      }
      lines.push(line.to_owned())
    }
  }
  let r : Reader = { lines, cursor: 0, }
  let mesh : Mesh = {
    nodes: [],
    ids: [],
    bars: [],
    elements: [],
    groups: [],
    entities: [],
    point_groups: {},
    point_names: {},
    line_names: {},
  }
  let labels : Map[Int32, Int32] = Map([])
  r.expect("$MeshFormat")
  let header = r.fields(3)
  guard header[0] == "2.2" && header[1] == "0" && header[2] == "8" else {
    raise BadMesh("expected Gmsh 2.2 ASCII with 8-byte reals")
  }
  r.expect("$EndMeshFormat")
  let mut named = false
  while r.cursor < lines.length() {
    let key = r.read()
    match key {
      "$PhysicalNames" => {
        guard !named else { raise BadMesh("duplicate PhysicalNames") }
        named = true
        read_names(r, mesh)
      }
      "$Nodes" => {
        guard mesh.nodes.is_empty() else { raise BadMesh("duplicate Nodes") }
        read_nodes(r, mesh, labels, length_scale)
      }
      "$Elements" => {
        guard !mesh.nodes.is_empty() && mesh.bars.is_empty() else {
          raise BadMesh("missing nodes or repeated elements")
        }
        read_elements(r, mesh, labels)
      }
      "$NodeData" | "$ElementData" | "$Comments" => {
        guard key == "$Comments" || discard_results else {
          raise BadMesh(
            "result block supplied; set discard_results to import geometry only",
          )
        }
        let stop = "$End" + key[1:].to_owned()
        while r.read() != stop {
          ()
        }
      }
      _ => raise BadMesh("unsupported MSH block \{key}")
    }
  }
  guard !mesh.bars.is_empty() else { raise BadMesh("missing Elements") }
  mesh
}
