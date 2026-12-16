///|
test "Multiple stationary points and a repeated root are retained" {
  // (t-.2)(t-.5)^2(t-.9)
  let roots = isolate([0.045, -0.455, 1.53, -2.1, 1.0])
  for x in [0.2, 0.5, 0.9] {
    assert_true(roots.any(r => (r - x).abs() < 1.0e-8))
  }
}

///|
test "Unsymmetrical triangular load peaks between grid stations" {
  let m : Model = {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 5.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        e: 2.0e8,
        area: 0.1,
        inertia: 0.002,
        density: 0.0,
        truss: false,
        release_a: true,
        release_b: true,
      },
    ],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 4, value: 0.0, },
    ],
    springs: [],
  }
  let q = empty_load()
  q.lines.push({
    bar: 0,
    x0: 0.0,
    x1: 5.0,
    qx0: 0.0,
    qx1: 0.0,
    qy0: 0.0,
    qy1: -12.0,
  })
  let stations = motion_sections(m, q, solve(m, q), 0)
  let t = (1.0 - (8.0 / 15.0).sqrt()).sqrt()
  // v' is proportional to 10 t^2 - 5 t^4 - 7/3
  assert_true(stations.any(p => (p.x - 5.0 * t).abs() < 1.0e-9 && p.dy < 0.0))
  assert_true(
    stations.any(p => p.x > 0.0 && p.x < 5.0 && p.rotation.abs() < 1.0e-14),
  )
}
