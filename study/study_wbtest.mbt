///|
fn close(actual : Double, expected : Double) -> Unit raise {
  assert_true((actual - expected).abs() <= 2.0e-10 * (1.0 + expected.abs()))
}

///|
fn girder(a : Int32, b : Int32) -> @frame.Member {
  {
    a,
    b,
    e: 120000.0,
    area: 2.0,
    inertia: 0.25,
    density: 0.0,
    truss: false,
    release_a: false,
    release_b: false,
  }
}

///|
fn beam(length~ : Double = 8.0, level~ : Double = 0.0) -> @frame.Model {
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: length, y: 0.0, }],
    members: [girder(0, 1)],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: level, },
      { dof: 4, value: level, },
    ],
    springs: [],
  }
}

///|
fn response(kind : String, x : Double) -> Probe {
  { name: kind, kind, index: 0, x, right: true, }
}

///|
fn route(reverse~ : Bool = false) -> Array[Leg] {
  [{ bar: 0, reverse, }]
}

///|
fn wheel(force : Double) -> Array[Axle] {
  [{ offset: 0.0, weight: force, }]
}

///|
test "physical load factors keep settlements unscaled and preserve simultaneous responses" {
  let p = @frame.empty_load()
  p.points.push({ bar: 0, x: 4.0, px: 0.0, py: -10.0, })
  let q = @frame.empty_load()
  q.lines.push({
    bar: 0,
    x0: 0.0,
    x1: 8.0,
    qx0: 0.0,
    qx1: 0.0,
    qy0: -2.0,
    qy1: -2.0,
  })
  let loads : Array[Case] = [
    { name: "live", load: p, },
    { name: "dead", load: q, },
  ]
  let probes = [response("moment", 4.0), response("v", 4.0)]
  let results = envelope(
    beam(level=0.125),
    loads,
    [
      {
        name: "service",
        factors: [
          { source: "dead", scale: 1.0, },
          { source: "live", scale: 1.0, },
        ],
      },
      { name: "reverse", factors: [{ source: "live", scale: -2.0, }], },
    ],
    probes,
  )
  close(results.maxima[0].value, 36.0)
  close(results.minima[0].value, -40.0)
  assert_eq(results.minima[1].name, "service")
  let service = results.governing(0)
  close(
    service[1],
    0.125 - 10.0 * 512.0 / (48.0 * 30000.0) - 10.0 * 4096.0 / (384.0 * 30000.0),
  )
  close(
    results.governing(0, maximum=false)[1],
    0.125 + 20.0 * 512.0 / (48.0 * 30000.0),
  )
  close(p.points[0].py, -10.0)
  let original = envelope(beam(), loads, [], probes)
  assert_eq(original.minima[0].name, "dead")
  close(original.values[0][0], 20.0)
}

///|
test "influence line keeps exact shear at contact distinct from both limits" {
  let probes = [
    response("moment", 4.0),
    response("shear", 4.0),
    response("v", 4.0),
  ]
  let line = influence(beam(level=8.0), route(), probes)
  let p = line.line()
  close(p.tracks[0].maximum.value, 2.0)
  close(p.tracks[2].minimum.value, -512.0 / (48.0 * 30000.0))
  close(p.sample(4.0)[1], -0.5)
  close(p.sample(4.0, side="before")[1], -0.5)
  close(p.sample(4.0, side="after")[1], 0.5)
  assert_eq(p.tracks[1].maximum.side, "after")
  assert_eq(p.tracks[1].minimum.side, "at")
  close(p.tracks[0].integral, 8.0)
  close(p.integrate(2.0, 6.0)[0], 6.0)
  close(p.integrate(0.0, 8.0)[1], 0.0)
  close(p.tracks[2].integral, -5.0 * 4096.0 / (384.0 * 30000.0))
  p.events[1] = -1.0
  p.tracks[0].values[1] = 0.0
  close(line.apply(wheel(2.0)).sample(4.0)[0], 4.0)
}

///|
test "reversal changes wheel travel direction but not local cut orientation" {
  let probes = [response("moment", 2.0), response("shear", 2.0)]
  let p = influence(beam(), route(reverse=true), probes).line()
  close(p.tracks[0].maximum.position, 6.0)
  close(p.sample(6.0, side="before")[1], 0.75)
  close(p.sample(6.0, side="after")[1], -0.25)
  close(p.sample(6.0)[1], -0.25)
  close(p.sample(8.0, side="after")[1], 0.0)
}

///|
test "exact interior extremum off the response cut" {
  let p = influence(beam(), route(), [response("v", 2.0)]).line()
  let where_ = (60.0 / 3.0).sqrt()
  close(p.tracks[0].minimum.position, 8.0 - where_)
  close(
    p.tracks[0].minimum.value,
    -2.0 * where_ * (60.0 - where_ * where_) / (6.0 * 8.0 * 30000.0),
  )
  close(p.sample(p.tracks[0].minimum.position)[0], p.tracks[0].minimum.value)
}

///|
test "narrow tandem crossing and non-contact gap retain preload" {
  let load = @frame.empty_load()
  load.points.push({ bar: 0, x: 4.0, px: 0.0, py: -2.0, })
  let probes = [response("moment", 4.0), response("shear", 4.0)]
  let p = moving(
    beam(),
    load,
    route(),
    [{ offset: 0.0, weight: 1.0, }, { offset: 0.00001, weight: 3.0, }],
    probes,
  )
  close(p.tracks[0].maximum.position, 4.00001)
  close(p.tracks[0].maximum.value, 12.0 - 0.000005)
  close(p.sample(4.000005)[1], -2.0 + 2.0 * 0.000005 / 8.0)
  let q = moving(
    beam(),
    load,
    route(),
    [{ offset: 0.0, weight: 1.0, }, { offset: 10.0, weight: 3.0, }],
    probes,
  )
  close(q.finish, 18.0)
  for x in [-1.0, 9.0, 19.0] {
    close(q.sample(x)[0], 4.0)
  }
}

///|
test "events reached through decimal sums coincide at one physical station" {
  let p = moving(
    beam(length=0.3),
    @frame.empty_load(),
    route(),
    [{ offset: 0.0, weight: 1.0, }, { offset: 0.2, weight: 2.0, }],
    [response("shear", 0.1)],
  )
  assert_eq(p.events.length(), 5)
  close(p.sample(0.3)[0], -2.0 / 3.0)
  close(p.sample(0.3, side="after")[0], 4.0 / 3.0)
}

///|
test "inclined reversed span, exact joint contact and actual load reconstruction" {
  let m : @frame.Model = {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 3.0, y: 4.0, }, { x: 9.0, y: 4.0, }],
    members: [girder(1, 0), girder(1, 2)],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 2, value: 0.0, },
    ],
    springs: [{ dof: 7, k: 100.0, }],
  }
  let legs : Array[Leg] = [
    { bar: 0, reverse: true, },
    { bar: 1, reverse: false, },
  ]
  let axles : Array[Axle] = [
    { offset: 0.0, weight: 3.0, },
    { offset: 1.5, weight: 2.0, },
  ]
  let probes : Array[Probe] = [
    response("v", 1.0),
    response("axial", 1.0),
    response("rotation", 2.0),
    { name: "v2", kind: "displacement", index: 7, x: 0.0, right: true, },
    { name: "r", kind: "reaction", index: 2, x: 0.0, right: true, },
    { name: "cut", kind: "shear", index: 1, x: 1.75, right: false, },
  ]
  let p = moving(m, @frame.empty_load(), legs, axles, probes, fx=0.4)
  let joint = vehicle_load(m, legs, wheel(2.0), 5.0)
  assert_eq(joint.points.length(), 0)
  assert_eq(joint.nodal.length(), 2)
  close(joint.nodal[1].value, -2.0)
  for x in [0.0, 1.0, 4.0, 4.75, 5.0, 6.75, 8.25, 8.6, 11.3, 12.5] {
    let load = vehicle_load(m, legs, axles, x, fx=0.4, cuts=probes)
    let direct = evaluate(m, load, probes)
    let predicted = p.sample(x)
    for j in 0..<probes.length() {
      close(predicted[j], direct[j])
    }
  }
}

///|
test "invalid inputs fail before reporting a governing result" {
  let m = beam()
  let q = response("v", 4.0)
  assert_true(
    try {
      ignore(influence(m, route(), [q, q]))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(influence(m, [route()[0], route()[0]], [q]))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(influence(m, route(), [response("shear", -1.0)]))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(influence(m, route(), [q], fy=0.0))
      false
    } catch {
      _ => true
    },
  )
  let l = influence(m, route(), [q])
  assert_true(
    try {
      ignore(l.apply(wheel(-1.0)))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(l.apply([{ offset: 0.1, weight: 1.0, }]))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(l.apply(wheel(1.0), baseline=Some([])))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(l.line().sample(0.25, side="left"))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(l.line().integrate(2.0, 1.0))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(
        combine([{ name: "Q", load: @frame.empty_load(), }], [
          { source: "P", scale: 1.0, },
        ]),
      )
      false
    } catch {
      _ => true
    },
  )
}
