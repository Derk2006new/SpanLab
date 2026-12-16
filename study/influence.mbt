///|
/// A spatial influence line for each probe. The prepared data contains
/// unit-load increments only, independent of settlements and dead loads.
pub struct Influence {
  priv knots : Array[Double]
  priv segments : Array[Array[Cubic]]
  priv ordinates : Array[Array[Double]]
  priv probes : Array[Probe]
}

///|
/// A leg may be split at multiple response cuts. Local coordinates
/// decrease on a reversed leg. Load components keep their global direction.
priv struct Interval {
  bar : Int32
  x0 : Double
  x1 : Double
  local0 : Double
  local1 : Double
  from_node : Int32
  to_node : Int32
  px : Double
  py : Double
}

///|
fn intervals(
  model : @frame.Model,
  path : Array[Leg],
  probes : Array[Probe],
  fx : Double,
  fy : Double,
) -> Array[Interval] raise Error {
  guard !path.is_empty() && path.length() <= 4096 else {
    raise StudyLimit("a route needs 1..4096 legs")
  }
  guard finite(fx) && finite(fy) && (fx != 0.0 || fy != 0.0) else {
    raise InvalidRoute("expected a finite nonzero global load vector")
  }
  let mut station = 0.0
  let mut previous = -1
  let result = []
  for leg in path {
    let i = leg.bar
    let len = @frame.length(model, i)
    let m = model.members[i]
    guard !m.truss else {
      raise InvalidRoute("a wheel path must follow beam members")
    }
    let first = if leg.reverse { m.b } else { m.a }
    let last = if leg.reverse { m.a } else { m.b }
    guard previous == -1 || first == previous else {
      raise InvalidRoute("route discontinuity at member " + i.to_string())
    }
    let c = (model.nodes[m.b].x - model.nodes[m.a].x) / len
    let s = (model.nodes[m.b].y - model.nodes[m.a].y) / len
    let px = checked(c * fx + s * fy)
    let py = checked(c * fy - s * fx)
    let cuts = [0.0, len]
    for p in probes {
      if p.index == i &&
        p.kind != "reaction" &&
        p.kind != "displacement" &&
        p.x > 0.0 &&
        p.x < len {
        cuts.push(p.x)
      }
    }
    cuts.sort()
    let mut local0 = if leg.reverse { len } else { 0.0 }
    let next = checked(station + len)
    let mut x0 = station
    for k in 1..<cuts.length() {
      let local1 = if leg.reverse {
        cuts[cuts.length() - 1 - k]
      } else {
        cuts[k]
      }
      if local1 == local0 {
        continue
      }
      let x1 = station + (if leg.reverse { len - local1 } else { local1 })
      guard x1 > x0 && x0 + (x1 - x0) / 8.0 > x0 && x1 - (x1 - x0) / 8.0 < x1 else {
        raise NumericalStudy("route scale cannot resolve section spacing")
      }
      let from_node = if x0 == station { first } else { -1 }
      let to_node = if x1 == next { last } else { -1 }
      result.push({
        bar: i,
        x0,
        x1,
        local0,
        local1,
        from_node,
        to_node,
        px,
        py,
      })
      guard result.length() <= 8192 else {
        raise StudyLimit("too many route cuts")
      }
      x0 = x1
      local0 = local1
    }
    station = next
    previous = last
  }
  result
}

///|
fn add_force(
  load : @frame.Load,
  part : Interval,
  fraction : Double,
  fx : Double,
  fy : Double,
  weight : Double,
) -> Unit raise StudyError {
  let node = if fraction == 0.0 {
    part.from_node
  } else if fraction == 1.0 {
    part.to_node
  } else {
    -1
  }
  if node >= 0 {
    // At a shared node there is a single contact force. Applying it to
    // each adjacent member separately would double the contact reaction.
    load.nodal.push({ dof: 3 * node, value: checked(fx * weight), })
    load.nodal.push({ dof: 3 * node + 1, value: checked(fy * weight), })
  } else {
    let x = if fraction == 0.0 {
      part.local0
    } else if fraction == 1.0 {
      part.local1
    } else {
      let u = part.local0 + (part.local1 - part.local0) * fraction
      guard u != part.local0 && u != part.local1 else {
        raise NumericalStudy("member coordinates cannot resolve moving force")
      }
      u
    }
    load.points.push({
      bar: part.bar,
      x,
      px: checked(part.px * weight),
      py: checked(part.py * weight),
    })
  }
}

///|
/// One contact position is solved for every probe at once. Segment
/// coefficients follow from cubic Hermite load interpolation; direct
/// section terms are also cubic or lower between contact/cut crossings.
fn unit_response(
  system : @frame.System,
  model : @frame.Model,
  probes : Array[Probe],
  part : Interval,
  fraction : Double,
  fx : Double,
  fy : Double,
) -> Array[Double] raise Error {
  let load = @frame.empty_load()
  add_force(load, part, fraction, fx, fy, 1.0)
  observe(model, load, system.solve(load), probes)
}

///|
/// Prepare reusable moving-load increments. The direction is a global
/// force vector per unit axle weight; it is not silently normalized.
pub fn influence(
  model : @frame.Model,
  path : Array[Leg],
  probes : Array[Probe],
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> Influence raise Error {
  check_probes(model, probes)
  let parts = intervals(model, path, probes, fx, fy)
  let n = probes.length()
  guard parts.length().to_int64() * n.to_int64() <= 262144L else {
    raise StudyLimit("influence observation budget exceeded")
  }
  // Homogeneous restraints avoid subtracting two large settlement
  // responses to recover a tiny unit-load increment.
  let free_model : @frame.Model = {
    nodes: model.nodes,
    members: model.members,
    supports: model.supports.map(s => { dof: s.dof, value: 0.0, }),
    springs: model.springs,
  }
  let system = @frame.prepare(free_model)
  let knots = [0.0]
  let segments : Array[Array[Cubic]] = Array::makei(n, _ => [])
  let ordinates : Array[Array[Double]] = Array::makei(n, _ => [])
  let first = unit_response(system, free_model, probes, parts[0], 0.0, fx, fy)
  for j in 0..<n {
    ordinates[j].push(first[j])
  }
  for part in parts {
    let a = unit_response(system, free_model, probes, part, 0.125, fx, fy)
    let b = unit_response(system, free_model, probes, part, 0.375, fx, fy)
    let c = unit_response(system, free_model, probes, part, 0.625, fx, fy)
    let d = unit_response(system, free_model, probes, part, 0.875, fx, fy)
    let last = unit_response(system, free_model, probes, part, 1.0, fx, fy)
    for j in 0..<n {
      segments[j].push(fit_piece(part.x0, part.x1, a[j], b[j], c[j], d[j]))
      ordinates[j].push(last[j])
    }
    knots.push(part.x1)
  }
  { knots, segments, ordinates, probes: probes.copy(), }
}

///|
pub fn Influence::length(self : Influence) -> Double {
  self.knots[self.knots.length() - 1]
}

///|
/// Return an independently writable copy of the unit-load observations.
pub fn Influence::line(self : Influence) -> Passage raise Error {
  let tracks = []
  for j in 0..<self.probes.length() {
    tracks.push(finish_track(self.segments[j].copy(), self.ordinates[j].copy()))
  }
  {
    length: self.length(),
    finish: self.length(),
    probes: self.probes.copy(),
    baseline: Array::make(self.probes.length(), 0.0),
    events: self.knots.copy(),
    tracks,
  }
}
