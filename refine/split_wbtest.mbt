///|
fn beam() -> @frame.Model {
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 6.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        e: 2.0e11,
        area: 0.01,
        inertia: 0.00008,
        density: 7850.0,
        truss: false,
        release_a: false,
        release_b: true,
      },
    ],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 2, value: 0.0, },
      { dof: 4, value: -0.002, },
    ],
    springs: [{ dof: 3, k: 2.0e6, }],
  }
}

///|
test "point at subdivision, partial ramps, thermal strain and settlement survive" {
  let shape = beam()
  let r = uniform(shape, 4)
  let load : @frame.Load = {
    points: [{ bar: 0, x: 3.0, px: 200.0, py: -12000.0, }],
    lines: [
      {
        bar: 0,
        x0: 0.75,
        x1: 4.0,
        qx0: 40.0,
        qx1: -10.0,
        qy0: -2000.0,
        qy1: -500.0,
      },
    ],
    strains: [{ bar: 0, value: 0.0004, }],
    nodal: [],
  }
  let probes : Array[@study.Probe] = [
    { name: "before", index: 0, x: 3.0, kind: "shear", right: false, },
    { name: "after", index: 0, x: 3.0, kind: "shear", right: true, },
    { name: "bend", index: 0, x: 2.6, kind: "moment", right: true, },
    { name: "motion", index: 0, x: 2.6, kind: "v", right: true, },
  ]
  let report = r.compare(load, probes)
  assert_true((report.coarse[0] - report.coarse[1] - 12000.0).abs() < 1.0e-8)
  for d in report.difference {
    assert_true(d.abs() < 1.0e-7)
  }
  assert_true(
    (report.energy_before / report.energy_after - 1.0).abs() < 1.0e-10,
  )
  assert_true(!r.model.members[0].release_b && r.model.members[3].release_b)
  let route = r.route([{ bar: 0, reverse: true, }])
  assert_eq(route[0].bar, 3)
  assert_eq(route[3].bar, 0)
}

///|
test "modal refinement preserves sign invariance, masks zero common translations" {
  let mac = translation_mac([2.0, 3.0, 9.0], [-4.0, -6.0, 0.0], 1)
  assert_true(mac is Some(x) && (x - 1.0).abs() < 1.0e-12)
  assert_true(translation_mac([0.0, 0.0, 1.0], [1.0, 0.0, 1.0], 1) is None)
  let model = beam()
  let levels = convergence(model, [1, 2, 4, 8], 1)
  assert_eq(levels.length(), 4)
  assert_true(levels[3].frequencies[0] < levels[0].frequencies[0])
  assert_true(levels[3].changes[0] is Some(x) && x < 0.002)
}
