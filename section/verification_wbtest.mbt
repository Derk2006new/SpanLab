///|
test "Hollow section winding, translated inertia and rotated principal values" {
  let shape = box_section(6.0, 4.0, 1.0, 1.0)
  let p = shape.properties()
  assert_true((p.area - 16.0).abs() < 1.0e-12)
  assert_true((p.ixx - 88.0 / 3.0).abs() < 1.0e-12)
  assert_true((p.iyy - 184.0 / 3.0).abs() < 1.0e-12)
  let rotated = shape.rotate(0.47).properties()
  assert_true((p.ixx - rotated.principal_min).abs() < 1.0e-11)
  assert_true((p.iyy - rotated.principal_max).abs() < 1.0e-11)
  assert_true((Some(rotated.stress(0.0, 1.0)) catch { _ => None }) is None)
  let shift = fn(a : Array[Vertex]) -> Array[Vertex] {
    a.rev().map(v => { x: v.x + 1.0e7, y: v.y - 1.0e6, })
  }
  let moved : Shape = {
    outer: shift(shape.outer),
    holes: [shift(shape.holes[0])],
  }
  assert_true((moved.properties().ixx - p.ixx).abs() < 1.0e-10)
  let tube = circular(2.0, bore=1.0)
  assert_true((tube.ixx - 15.0 * 3.141592653589793 / 64.0).abs() < 1.0e-12)
}

///|
test "Reject intersecting outline, a hole touching the shell and nested holes" {
  let crossed : Shape = {
    outer: [
      { x: 0.0, y: 0.0, },
      { x: 3.0, y: 2.0, },
      { x: 0.0, y: 2.0, },
      { x: 3.0, y: 0.0, },
    ],
    holes: [],
  }
  let outline = rectangle(4.0, 6.0)
  let touching : Shape = { outer: outline.outer, holes: [outline.outer], }
  let ring = box_section(4.0, 6.0, 0.5, 0.5)
  let nested : Shape = {
    outer: ring.outer,
    holes: [ring.holes[0], box_section(4.0, 6.0, 1.0, 1.0).holes[0]],
  }
  for shape in [crossed, touching, nested] {
    assert_true((Some(shape.properties()) catch { _ => None }) is None)
  }
}

///|
test "Normal stress extremum differs from bending moment extremum under axial line load" {
  let p = rectangle(1.0, 2.0).properties()
  let m : @frame.Model = {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 6.0, y: 0.0, }],
    members: [
      p.apply_to({
        a: 0,
        b: 1,
        e: 2.0e8,
        area: 1.0,
        inertia: 1.0,
        density: 0.0,
        truss: false,
        release_a: true,
        release_b: true,
      }),
    ],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 4, value: 0.0, },
    ],
    springs: [],
  }
  let l = @frame.empty_load()
  l.lines.push({
    bar: 0,
    x0: 0.0,
    x1: 6.0,
    qx0: 6.0,
    qx1: 6.0,
    qy0: -2.0,
    qy1: -2.0,
  })
  let r = p.stress_range(m, l, @frame.solve(m, l), 0)
  // sigma_bottom = 3(6-x)+1.5 x (6-x)
  assert_true((r.bottom.maximum.x - 2.0).abs() < 1.0e-10)
  assert_true((r.bottom.maximum.stress - 24.0).abs() < 1.0e-9)
  assert_true((r.top.minimum.x - 4.0).abs() < 1.0e-10)
}
