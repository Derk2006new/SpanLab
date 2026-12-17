///|
/// Nodal test vector and optional released rotations for virtual work.
/// Keys in the map are twice the bar index plus zero (a) or one (b).
pub(all) struct VirtualMotion {
  nodal : Array[Double]
  hinges : Map[Int32, Double]
}

///|
/// Forcing in the supplied basis. Track i corresponds to vector i.
/// The event coordinates are in units of travel, not time.
pub(all) struct Projection {
  events : Array[Double]
  tracks : Array[Track]
}

///|
fn end_angle(
  v : VirtualMotion,
  dof : Int32,
  end : Int32,
  released : Bool,
) -> Double raise StudyError {
  if !released {
    return v.nodal[dof + 2]
  }
  guard v.hinges.get(end) is Some(angle) else {
    raise InvalidStudy(
      "missing independent hinge rotation at end " + end.to_string(),
    )
  }
  checked(angle)
}

///|
/// An Euler-Bernoulli test displacement is linear along the member
/// and cubic in the normal direction. Transform the force to these
/// axes first, then contract it with the Hermite shape functions.
/// Compose analytically with t in [-1,1] to retain reversed paths.
fn work_piece(
  model : @frame.Model,
  p : Interval,
  v : VirtualMotion,
) -> Cubic raise Error {
  let m = model.members[p.bar]
  let a = 3 * m.a
  let b = 3 * m.b
  let l = @frame.length(model, p.bar)
  let c = (model.nodes[m.b].x - model.nodes[m.a].x) / l
  let s = (model.nodes[m.b].y - model.nodes[m.a].y) / l
  let ua = c * v.nodal[a] + s * v.nodal[a + 1]
  let ub = c * v.nodal[b] + s * v.nodal[b + 1]
  let va = c * v.nodal[a + 1] - s * v.nodal[a]
  let vb = c * v.nodal[b + 1] - s * v.nodal[b]
  let ra = l * end_angle(v, a, 2 * p.bar, m.release_a)
  let rb = l * end_angle(v, b, 2 * p.bar + 1, m.release_b)
  let dir = if p.local0 < p.local1 { 1.0 } else { -1.0 }
  // At midspan the two slope basis functions have values +1/8 and -1/8.
  let center = 0.5 * (va + vb) + 0.125 * (ra - rb)
  let slope = 0.75 * (vb - va) - 0.125 * (ra + rb)
  {
    x0: p.x0,
    x1: p.x1,
    c0: checked(p.px * (0.5 * (ua + ub)) + p.py * center),
    c1: checked(dir * (p.px * (0.5 * (ub - ua)) + p.py * slope)),
    c2: checked(p.py * (0.125 * (rb - ra))),
    c3: checked(dir * p.py * (0.25 * (va - vb) + 0.125 * (ra + rb))),
  }
}

///|
/// Assemble a generalized force without forming a new nodal load vector
/// at each time sample. Endpoints are evaluated directly at the joint so
/// that the same axle cannot be counted twice.
pub fn project(
  model : @frame.Model,
  path : Array[Leg],
  axles : Array[Axle],
  vectors : Array[VirtualMotion],
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> Projection raise Error {
  check_axles(axles)
  let parts = intervals(model, path, [], fx, fy)
  let knots = [0.0]
  let nodes = [parts[0].from_node]
  for p in parts {
    knots.push(p.x1)
    nodes.push(p.to_node)
  }
  let (paths, events) = paths_and_events(knots, axles)
  let size = events.length().to_int64() * vectors.length().to_int64()
  guard vectors.length() > 0 &&
    size <= 262144L &&
    size * paths.length().to_int64() <= 8388608L else {
    raise StudyLimit("projection budget exceeded or basis is empty")
  }
  let tracks = []
  for v in vectors {
    guard v.nodal.length() == 3 * model.nodes.length() else {
      raise InvalidStudy("expected three motion components per node")
    }
    let values = []
    for n in nodes {
      values.push(checked(v.nodal[3 * n] * fx + v.nodal[3 * n + 1] * fy))
    }
    let segments = []
    for p in parts {
      segments.push(work_piece(model, p, v))
    }
    tracks.push(train_track(segments, values, paths, events, 0.0))
  }
  { events, tracks, }
}
