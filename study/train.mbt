///|
/// Every shifted route knot is an axle entering, reaching a cut/joint
/// or leaving. Using the same computed coordinate for comparisons and
/// output avoids cancellation in (event - axle.offset) at a shear jump.
priv struct AxlePath {
  marks : Array[Double]
  weight : Double
}

///|
fn check_axles(axles : Array[Axle]) -> Unit raise StudyError {
  guard !axles.is_empty() && axles.length() <= 256 else {
    raise StudyLimit("a vehicle needs 1..256 axles")
  }
  guard axles[0].offset == 0.0 else {
    raise InvalidStudy("first axle offset must be zero")
  }
  for i, a in axles {
    guard finite(a.offset) &&
      finite(a.weight) &&
      a.weight > 0.0 &&
      (i == 0 || a.offset > axles[i - 1].offset) else {
      raise InvalidStudy(
        "expected positive weights and strictly increasing offsets",
      )
    }
  }
}

///|
fn paths_and_events(
  knots : Array[Double],
  axles : Array[Axle],
) -> (Array[AxlePath], Array[Double]) raise StudyError {
  let all = []
  let paths : Array[AxlePath] = []
  guard knots.length().to_int64() * axles.length().to_int64() <= 131072L else {
    raise StudyLimit("too many axle events")
  }
  for axle in axles {
    let marks = []
    for knot in knots {
      let coordinate = checked(axle.offset + knot)
      marks.push(coordinate)
      all.push(coordinate)
    }
    paths.push({ marks, weight: axle.weight, })
  }
  all.sort()
  let events = []
  let mut previous = -1.0
  for x in all {
    // A travel coordinate reached by two arithmetic paths (e.g. 0.3 and
    // 0.1 + 0.2) may differ by a few ulps. Treat such contacts as one
    // event, but never silently erase a segment of a single axle path.
    if previous < 0.0 || x - previous > 8.0 * 2.220446049250313e-16 * x {
      events.push(x)
      previous = x
    }
  }
  for path in paths {
    for i, x in path.marks {
      let k = lower_bound(events, x)
      if k == events.length() || events[k] != x {
        path.marks[i] = events[k - 1]
      }
    }
    for i in 1..<path.marks.length() {
      guard path.marks[i - 1] < path.marks[i] else {
        raise NumericalStudy("vehicle length erases a route interval")
      }
    }
  }
  (paths, events)
}

///|
/// Express y(alpha + beta*t) on a common event interval. Analytic
/// composition preserves curvature even for closely spaced axles.
fn Cubic::restrict_to(
  self : Cubic,
  lo : Double,
  hi : Double,
  a : Double,
  b : Double,
) -> Cubic raise StudyError {
  let beta = (b - a) / (hi - lo)
  let alpha = (a - lo) / (hi - lo) + (b - lo) / (hi - lo) - 1.0
  {
    x0: a,
    x1: b,
    c0: self.at_t(alpha),
    c1: checked(
      beta * (self.c1 + alpha * (2.0 * self.c2 + 3.0 * self.c3 * alpha)),
    ),
    c2: checked(beta * beta * (self.c2 + 3.0 * self.c3 * alpha)),
    c3: checked(beta * beta * beta * self.c3),
  }
}

///|
fn train_track(
  segments : Array[Cubic],
  ordinates : Array[Double],
  paths : Array[AxlePath],
  events : Array[Double],
  base : Double,
) -> Track raise StudyError {
  let values = []
  let pieces = []
  let cursors = Array::make(paths.length(), 0)
  let last = events.length() - 1
  for i, x in events {
    let mut y = base
    let mut c0 = base
    let mut c1 = 0.0
    let mut c2 = 0.0
    let mut c3 = 0.0
    for j, path in paths {
      let marks = path.marks
      if x < marks[0] || x > marks[marks.length() - 1] {
        continue
      }
      let mut k = cursors[j]
      while k + 1 < marks.length() && x >= marks[k + 1] {
        k += 1
      }
      cursors[j] = k
      let w = path.weight
      if x == marks[k] {
        y += w * ordinates[k]
      } else {
        let t = 2.0 * ((x - marks[k]) / (marks[k + 1] - marks[k])) - 1.0
        y += w * segments[k].at_t(t)
      }
      if i < last && k + 1 < marks.length() {
        let r = segments[k].restrict_to(
          marks[k],
          marks[k + 1],
          x,
          events[i + 1],
        )
        c0 += w * r.c0
        c1 += w * r.c1
        c2 += w * r.c2
        c3 += w * r.c3
      }
    }
    values.push(checked(y))
    if i < last {
      pieces.push({
        x0: x,
        x1: events[i + 1],
        c0: checked(c0),
        c1: checked(c1),
        c2: checked(c2),
        c3: checked(c3),
      })
    }
  }
  finish_track(pieces, values)
}

///|
/// Evaluate another vehicle with the precomputed unit-load curves. The
/// baseline, if supplied, is one fixed response per original observation.
/// No additional system solves are needed, regardless of the axle count.
pub fn Influence::apply(
  self : Influence,
  axles : Array[Axle],
  baseline~ : Array[Double]? = None,
) -> Passage raise Error {
  check_axles(axles)
  let n = self.probes.length()
  let base = match baseline {
    None => Array::make(n, 0.0)
    Some(v) => {
      guard v.length() == n else {
        raise InvalidStudy("baseline dimension mismatch")
      }
      for x in v {
        guard finite(x) else {
          raise InvalidStudy("nonfinite baseline response")
        }
      }
      v.copy()
    }
  }
  let (paths, events) = paths_and_events(self.knots, axles)
  let cells = events.length().to_int64() * n.to_int64()
  guard cells <= 524288L && cells * paths.length().to_int64() <= 16777216L else {
    raise StudyLimit("passage event or superposition budget exceeded")
  }
  let tracks = []
  for i in 0..<n {
    tracks.push(
      train_track(self.segments[i], self.ordinates[i], paths, events, base[i]),
    )
  }
  {
    length: self.length(),
    finish: events[events.length() - 1],
    probes: self.probes.copy(),
    baseline: base,
    events,
    tracks,
  }
}

///|
/// Full crossing from first contact to final exit on a directed path.
/// Static preload, free strains and support settlements contribute once.
pub fn moving(
  model : @frame.Model,
  base_load : @frame.Load,
  path : Array[Leg],
  axles : Array[Axle],
  probes : Array[Probe],
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> Passage raise Error {
  check_axles(axles)
  let base = evaluate(model, base_load, probes)
  let line = influence(model, path, probes, fx~, fy~)
  line.apply(axles, baseline=Some(base))
}

///|
/// Recover an actual global/member load vector at a specified front-axle
/// coordinate. Useful for reproducing a governing event with the static
/// solver and inspecting unmonitored sections. For a limit tagged before
/// or after, query an interior position on the corresponding side.
pub fn vehicle_load(
  model : @frame.Model,
  path : Array[Leg],
  axles : Array[Axle],
  position : Double,
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
  cuts~ : Array[Probe] = [],
) -> @frame.Load raise Error {
  guard finite(position) else {
    raise InvalidStudy("nonfinite vehicle position")
  }
  check_axles(axles)
  if !cuts.is_empty() {
    check_probes(model, cuts)
  }
  let parts = intervals(model, path, cuts, fx, fy)
  let knots = [0.0]
  for part in parts {
    knots.push(part.x1)
  }
  let (paths, _) = paths_and_events(knots, axles)
  let load = @frame.empty_load()
  for p in paths {
    let k = lower_bound(p.marks, position)
    if k == p.marks.length() || position < p.marks[0] {
      continue
    }
    if k == 0 {
      add_force(load, parts[0], 0.0, fx, fy, p.weight)
    } else {
      let u = (position - p.marks[k - 1]) / (p.marks[k] - p.marks[k - 1])
      add_force(load, parts[k - 1], u, fx, fy, p.weight)
    }
  }
  load
}
