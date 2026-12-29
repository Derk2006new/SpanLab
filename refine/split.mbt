///|
pub(all) suberror RefinementError {
  InvalidSplit(String)
  PrecisionLimit(String)
  ModeTracking(String)
}

///|
/// The first N nodes have exactly the same DOFs as the original mesh.
/// Children use the same orientation and physical units as their parent.
#derive(ToJson)
pub(all) struct Segment {
  child : Int32
  parent : Int32
  left : Double
  right : Double
  length : Double
}

///|
pub extend Segment with ToJson::{to_json}

///|
pub struct Refinement {
  model : @frame.Model
  children : Array[Array[Segment]]
  priv source : @frame.Model
}

///|
fn segment_length(a : @frame.Node, b : @frame.Node) -> Double {
  let dx = b.x - a.x
  let dy = b.y - a.y
  (dx * dx + dy * dy).sqrt()
}

///|
/// Split bending members. Interior transverse DOFs of a chain of pin-only
/// bars would form a mechanism, so bars cannot be subdivided by this API.
pub fn split(
  model : @frame.Model,
  divisions : Array[Int32],
) -> Refinement raise Error {
  guard divisions.length() == model.members.length() else {
    raise InvalidSplit("provide one subdivision count per member")
  }
  let mut total_nodes = model.nodes.length()
  let mut total_members = 0
  for i, n in divisions {
    guard n >= 1 && n <= 512 else {
      raise InvalidSplit("division count must be 1..512")
    }
    guard n == 1 || !model.members[i].truss else {
      raise InvalidSplit("subdivision of a truss would introduce a mechanism")
    }
    total_nodes += n - 1
    total_members += n
    guard total_nodes <= 512 && total_members <= 4096 else {
      raise InvalidSplit("refined mesh exceeds the static solver limit")
    }
  }
  ignore(@frame.prepare(model))
  let nodes = model.nodes.copy()
  let members : Array[@frame.Member] = []
  let children : Array[Array[Segment]] = []
  for i, bar in model.members {
    let n = divisions[i]
    let a = model.nodes[bar.a]
    let b = model.nodes[bar.b]
    let span = @frame.length(model, i)
    let mut prev = bar.a
    let mut left = 0.0
    let row = []
    for step in 1..<(n + 1) {
      let t = step.to_double() / n.to_double()
      let last = step == n
      let next = if last {
        bar.b
      } else {
        let idx = nodes.length()
        nodes.push({ x: a.x + (b.x - a.x) * t, y: a.y + (b.y - a.y) * t, })
        idx
      }
      let exact = segment_length(nodes[prev], nodes[next])
      let right = if last { span } else { span * t }
      guard exact > 0.0 && (exact / (right - left) - 1.0).abs() < 1.0e-9 else {
        raise PrecisionLimit(
          "subdivision loses geometric precision; recenter coordinates",
        )
      }
      let child = members.length()
      members.push({
        ..bar,
        a: prev,
        b: next,
        release_a: step == 1 && bar.release_a,
        release_b: last && bar.release_b,
      })
      row.push({ child, parent: i, left, right, length: exact, })
      prev = next
      left = right
    }
    children.push(row)
  }
  let refined : @frame.Model = { ..model, nodes, members, }
  for row in children {
    for i, seg in row {
      // Use the solver's own dimensional coordinate at the right endpoint.
      row[i] = { ..seg, length: @frame.length(refined, seg.child), }
    }
  }
  { model: refined, children, source: model, }
}

///|
pub fn uniform(
  model : @frame.Model,
  divisions : Int32,
) -> Refinement raise Error {
  guard divisions > 0 && divisions <= 512 else {
    raise InvalidSplit("invalid uniform refinement")
  }
  split(model, model.members.map(m => if m.truss { 1 } else { divisions }))
}

///|
fn Refinement::row(
  self : Refinement,
  bar : Int32,
) -> Array[Segment] raise Error {
  guard bar >= 0 &&
    bar < self.children.length() &&
    !self.children[bar].is_empty() else {
    raise InvalidSplit("parent member index out of range")
  }
  self.children[bar]
}

///|
fn Segment::position(self : Segment, x : Double) -> Double {
  if x <= self.left {
    return 0.0
  }
  if x >= self.right {
    return self.length
  }
  (x - self.left) / (self.right - self.left) * self.length
}

///|
/// At a new joint choose a section immediately before or after it.
/// This matters to shear and axial force when a wheel lands at the joint.
pub fn Refinement::locate(
  self : Refinement,
  bar : Int32,
  x : Double,
  right~ : Bool = true,
) -> (Int32, Double) raise Error {
  let row = self.row(bar)
  let last = row[row.length() - 1]
  guard x >= 0.0 && x <= last.right else {
    raise InvalidSplit("station outside parent member")
  }
  for s in row {
    if x < s.right || (!right && x == s.right) {
      return (s.child, s.position(x))
    }
  }
  (last.child, last.length)
}

///|
fn interp(a : Double, b : Double, t : Double) -> Double {
  if t == 0.0 {
    a
  } else if t == 1.0 {
    b
  } else {
    a * (1.0 - t) + b * t
  }
}

///|
/// Preserve distributed resultants when geometric roundoff makes the
/// actual child length differ slightly from the parent parameter span.
pub fn Refinement::load(
  self : Refinement,
  source : @frame.Load,
) -> @frame.Load raise Error {
  // Validate before chopping intervals. An invalid out-of-range load must
  // never appear to succeed just because it clips entirely off the mesh.
  ignore(@frame.prepare(self.source).equivalent_load(source))
  let out = @frame.empty_load()
  out.nodal.append(source.nodal)
  for p in source.points {
    let (bar, x) = self.locate(p.bar, p.x)
    out.points.push({ ..p, bar, x, })
  }
  for q in source.lines {
    let delta = q.x1 - q.x0
    for seg in self.row(q.bar) {
      let x0 = q.x0.max(seg.left)
      let x1 = q.x1.min(seg.right)
      if x0 >= x1 {
        continue
      }
      let a = (x0 - q.x0) / delta
      let b = (x1 - q.x0) / delta
      let k = (seg.right - seg.left) / seg.length
      let start = seg.position(x0)
      let finish = seg.position(x1)
      guard start < finish else {
        raise PrecisionLimit("load segment collapsed during subdivision")
      }
      out.lines.push({
        bar: seg.child,
        x0: start,
        x1: finish,
        qx0: k * interp(q.qx0, q.qx1, a),
        qx1: k * interp(q.qx0, q.qx1, b),
        qy0: k * interp(q.qy0, q.qy1, a),
        qy1: k * interp(q.qy0, q.qy1, b),
      })
      guard out.lines.length() <= 65536 else {
        raise InvalidSplit("too many subdivided line loads")
      }
    }
  }
  for e in source.strains {
    for seg in self.row(e.bar) {
      out.strains.push({ ..e, bar: seg.child, })
      guard out.strains.length() <= 65536 else {
        raise InvalidSplit("too many subdivided initial strains")
      }
    }
  }
  out
}

///|
pub fn Refinement::probe(
  self : Refinement,
  p : @study.Probe,
) -> @study.Probe raise Error {
  match p.kind {
    "reaction" | "displacement" => {
      guard p.index >= 0 && p.index < 3 * self.source.nodes.length() else {
        raise InvalidSplit("probe references a nonexistent source degree")
      }
      p
    }
    "u" | "v" | "rotation" | "axial" | "shear" | "moment" => {
      let (index, x) = self.locate(p.index, p.x, right=p.right)
      { ..p, index, x, }
    }
    _ => raise InvalidSplit("unknown probe type")
  }
}

///|
pub fn Refinement::route(
  self : Refinement,
  path : Array[@study.Leg],
) -> Array[@study.Leg] raise Error {
  let out : Array[@study.Leg] = []
  for leg in path {
    let row = self.row(leg.bar)
    for i in 0..<row.length() {
      let seg = if leg.reverse { row[row.length() - 1 - i] } else { row[i] }
      out.push({ bar: seg.child, reverse: leg.reverse, })
    }
  }
  out
}

///|
pub fn Refinement::masses(
  self : Refinement,
  original : Array[Double],
) -> Array[Double] raise Error {
  if original.is_empty() {
    return []
  }
  guard original.length() == 3 * self.source.nodes.length() else {
    raise InvalidSplit("nodal mass vector must cover the original model DOFs")
  }
  let extended = Array::make(3 * self.model.nodes.length(), 0.0)
  for i, v in original {
    guard v >= 0.0 && !v.is_inf() else {
      raise InvalidSplit("invalid nodal mass")
    }
    extended[i] = v
  }
  extended
}
