///|
fn fixed(i : Int32) -> Support {
  { dof: i, value: 0.0, }
}

///|
fn specimen(
  supports : Array[Support],
  pin_a~ : Bool = false,
  pin_b~ : Bool = false,
  truss~ : Bool = false,
) -> Model {
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 4.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        e: 2000.0,
        area: 3.0,
        inertia: 2.0,
        density: 1.0,
        release_a: pin_a,
        release_b: pin_b,
        truss,
      },
    ],
    supports,
    springs: [],
  }
}

///|
fn near(actual : Double, expected : Double) -> Unit raise {
  let tol = 5.0e-10 * expected.abs().max(1.0)
  if !((actual - expected).abs() <= tol) {
    fail(
      "expected " + expected.to_string() + ", received " + actual.to_string(),
    )
  }
}

///|
fn balanced(s : Solution) -> Unit raise {
  near(s.residual, 0.0)
  for a in s.balance {
    near(a, 0.0)
  }
}

///|
fn uniform_load(q : Double) -> Load {
  let load = empty_load()
  load.lines.push({
    bar: 0,
    x0: 0.0,
    x1: 4.0,
    qx0: 0.0,
    qx1: 0.0,
    qy0: q,
    qy1: q,
  })
  load
}

///|
test "cantilever superposes tip force, moment and axial load" {
  let model = specimen([fixed(0), fixed(1), fixed(2)])
  let load = empty_load()
  load.nodal.push({ dof: 3, value: 6.0, })
  load.nodal.push({ dof: 4, value: -12.0, })
  load.nodal.push({ dof: 5, value: 3.0, })
  let solved = solve(model, load)
  balanced(solved)
  near(solved.reactions[0], -6.0)
  near(solved.reactions[1], 12.0)
  near(solved.reactions[2], 45.0)
  let xs = [0.0, 1.5, 2.0, 3.75, 4.0]
  for i, s in sections(model, load, solved, 0, xs) {
    let x = xs[i]
    near(s.axial, 6.0)
    near(s.shear, 12.0)
    near(s.moment, 3.0 - 12.0 * (4.0 - x))
    near(s.u, 6.0 * x / 6000.0)
    near(s.rotation, (3.0 * x - 12.0 * x * (4.0 - 0.5 * x)) / 4000.0)
    near(s.v, (1.5 * x * x - 2.0 * x * x * (12.0 - x)) / 4000.0)
  }
}

///|
test "pin-pin element under uniform load recovers deflection with all nodal motions zero" {
  let model = specimen([fixed(0), fixed(1), fixed(4)], pin_a=true, pin_b=true)
  let load = uniform_load(-9.0)
  let s = solve(model, load)
  balanced(s)
  near(s.reactions[1], 18.0)
  near(s.reactions[4], 18.0)
  for u in s.displacements {
    near(u, 0.0)
  }
  near(s.ends[0][2], 0.0)
  near(s.ends[0][5], 0.0)
  near(s.local_displacements[0][2], -9.0 * 64.0 / (24.0 * 4000.0))
  near(s.local_displacements[0][5], 9.0 * 64.0 / (24.0 * 4000.0))
  let mid = section(model, load, s, 0, 2.0)
  near(mid.moment, 18.0)
  near(mid.v, -5.0 * 9.0 * 256.0 / (384.0 * 4000.0))
  near(mid.rotation, 0.0)
  near(section(model, load, s, 0, 3.0).v, section(model, load, s, 0, 1.0).v)
}

///|
test "one released rotation projects the fixed-end load as well as the stiffness" {
  let model = specimen([fixed(0), fixed(1), fixed(2), fixed(4)], pin_b=true)
  let load = uniform_load(-8.0)
  let sys = prepare(model)
  let s = sys.solve(load)
  balanced(s)
  near(s.reactions[1], 20.0)
  near(s.reactions[4], 12.0)
  near(s.reactions[2], 16.0)
  near(s.ends[0][5], 0.0)
  near(s.local_displacements[0][5], 8.0 * 64.0 / (48.0 * 4000.0))
  let eq = sys.equivalent_load(load)
  near(eq[1], -20.0)
  near(eq[2], -16.0)
  near(eq[4], -12.0)
  near(eq[5], 0.0)
  let k = local_stiffness(model, 0)
  let full = local_stiffness(model, 0, condensed=false)
  near(k[35], 0.0)
  near(k[14], 3000.0)
  near(full[35], 4000.0)
  // Swapping the restrained and hinged end reverses moment and rotation.
  let other = specimen([fixed(0), fixed(1), fixed(4), fixed(5)], pin_a=true)
  let b = solve(other, load)
  balanced(b)
  near(b.reactions[1], 12.0)
  near(b.reactions[5], -16.0)
  near(b.local_displacements[0][2], -s.local_displacements[0][5])
}

///|
test "partial triangular load has the correct centroid and section resultants" {
  let model = specimen([fixed(0), fixed(1), fixed(4)])
  let load = empty_load()
  load.lines.push({
    bar: 0,
    x0: 1.0,
    x1: 3.0,
    qx0: 0.0,
    qx1: 12.0,
    qy0: 0.0,
    qy1: -12.0,
  })
  let s = solve(model, load)
  balanced(s)
  near(s.reactions[0], -12.0)
  near(s.reactions[1], 5.0)
  near(s.reactions[4], 7.0)
  for x in [0.25, 1.5, 2.0, 2.25, 3.75] {
    let cut = section(model, load, s, 0, x)
    let a = (x - 1.0).max(0.0)
    let b = (x - 3.0).max(0.0)
    let uplift = 3.0 * a * a - 3.0 * b * b - 12.0 * b
    let integral = a * a * a - b * b * b - 6.0 * b * b
    near(cut.axial, 12.0 - uplift)
    near(cut.shear, 5.0 - uplift)
    near(cut.moment, 5.0 * x - integral)
    near(cut.u, (12.0 * x - integral) / 6000.0)
    let rotation = s.displacements[2] +
      (
        2.5 * x * x -
        a * a * a * a / 4.0 +
        b * b * b * b / 4.0 +
        2.0 * b * b * b
      ) /
      4000.0
    let v = s.displacements[2] * x +
      (
        5.0 * x * x * x / 6.0 -
        a * a * a * a * a / 20.0 +
        b * b * b * b * b / 20.0 +
        b * b * b * b / 2.0
      ) /
      4000.0
    near(cut.rotation, rotation)
    near(cut.v, v)
  }
  let critical = critical_sections(model, load, s, 0)
  assert_eq(critical.length(), 5)
  near(critical[2].x, 1.0 + (5.0 / 3.0).sqrt())
  near(critical[2].value.shear, 0.0)
}

///|
test "point loads have separate left and right limits, including end b" {
  let model = specimen([fixed(0), fixed(1), fixed(4)])
  for x in [0.0, 1.0, 2.0, 3.0, 4.0] {
    let load = empty_load()
    load.points.push({ bar: 0, x, px: 7.0, py: -10.0, })
    let s = solve(model, load)
    balanced(s)
    let left = section(model, load, s, 0, x, right=false)
    let right = section(model, load, s, 0, x)
    near(left.shear - right.shear, 10.0)
    near(left.axial - right.axial, 7.0)
    near(left.moment, right.moment)
    near(right.moment, 10.0 * x * (4.0 - x) / 4.0)
    near(left.v, -10.0 * x * x * (4.0 - x) * (4.0 - x) / (3.0 * 4.0 * 4000.0))
    near(left.v, right.v)
    near(left.u, right.u)
    near(left.rotation, right.rotation)
    let cuts = critical_sections(model, load, s, 0).filter(p => p.x == x)
    assert_eq(cuts.length(), 2)
    assert_true(!cuts[0].right && cuts[1].right)
  }
}

///|
test "fully restrained thermal bar with prescribed settlement and grounded spring" {
  let base = specimen(
    [fixed(0), fixed(1), { dof: 3, value: 0.008, }, fixed(4)],
    truss=true,
  )
  base.springs.push({ dof: 3, k: 100.0, })
  let load = empty_load()
  load.strains.push({ bar: 0, value: 0.003, })
  let plan = prepare(base)
  assert_true(plan.free.is_empty())
  let solved = plan.solve(load)
  balanced(solved)
  near(solved.reactions[0], 6.0)
  near(solved.reactions[3], -6.0)
  let s = section(base, load, solved, 0, 2.75)
  near(s.axial, -6.0)
  near(s.u, 0.0055)
  let sliding = specimen([fixed(0), fixed(1), fixed(4)], truss=true)
  let free = solve(sliding, load)
  near(free.displacements[3], 0.012)
  near(free.ends[0][0], 0.0)
}

///|
test "parallel springs, repeated loads and reuse do not alter a prepared snapshot" {
  let model = specimen([fixed(0), fixed(1), fixed(4)], truss=true)
  model.springs.push({ dof: 3, k: 250.0, })
  model.springs.push({ dof: 3, k: 750.0, })
  let plan = prepare(model)
  assert_eq(plan.free, [3])
  plan.free[0] = -1
  plan.stiffness[0] = 0.0
  model.nodes[0] = { x: 100.0, y: 200.0, }
  model.springs.clear()
  for p in [12.0, 0.0, -35.0] {
    let load = empty_load()
    load.nodal.push({ dof: 3, value: 0.25 * p, })
    load.nodal.push({ dof: 3, value: 0.75 * p, })
    let s = plan.solve(load)
    balanced(s)
    near(s.displacements[3], p / 2500.0)
    near(s.reactions[3], -p * 0.4)
    near(s.reactions[0], -p * 0.6)
  }
}

///|
test "diagonal truss transforms loads and preserves virtual work" {
  let m = specimen([fixed(0), fixed(1), fixed(4)], truss=true)
  m.nodes[1] = { x: 3.0, y: 4.0, }
  let load = empty_load()
  load.nodal.push({ dof: 3, value: 6.0, })
  let s = solve(m, load)
  balanced(s)
  near(s.displacements[3], 6.0 / (6000.0 / 5.0 * 0.36))
  near(s.reactions[0], -6.0)
  near(s.reactions[1], -8.0)
  near(s.reactions[4], 8.0)
  near(section(m, load, s, 0, 2.5).axial, 10.0)
  let t = transformation(m, 0)
  near(t[0], 0.6)
  near(t[1], 0.8)
  near(t[6], -0.8)
  near(t[35], 1.0)
}

///|
test "mechanisms and unsupported loads are rejected rather than restrained artificially" {
  let floating = specimen([fixed(0), fixed(1)], truss=true)
  assert_true(
    try {
      ignore(prepare(floating))
      false
    } catch {
      Mechanism(_) => true
      _ => false
    },
  )
  let model = specimen([fixed(0), fixed(1), fixed(4)], truss=true)
  let plan = prepare(model)
  let transverse = uniform_load(1.0)
  assert_true(
    try {
      ignore(plan.solve(transverse))
      false
    } catch {
      InvalidLoad(_) => true
      _ => false
    },
  )
  let torque = empty_load()
  torque.nodal.push({ dof: 2, value: 1.0, })
  assert_true(
    try {
      ignore(plan.solve(torque))
      false
    } catch {
      InvalidLoad(_) => true
      _ => false
    },
  )
  let outside = empty_load()
  outside.points.push({ bar: 0, x: 4.1, px: 10.0, py: 0.0, })
  assert_true(
    try {
      ignore(plan.solve(outside))
      false
    } catch {
      InvalidLoad(_) => true
      _ => false
    },
  )
  let s = plan.solve(empty_load())
  assert_true(
    try {
      ignore(section(model, empty_load(), s, 0, -0.1))
      false
    } catch {
      InvalidStation(_) => true
      _ => false
    },
  )
  model.supports.push(fixed(1))
  assert_true(
    try {
      ignore(prepare(model))
      false
    } catch {
      InvalidModel(_) => true
      _ => false
    },
  )
  model.nodes[1] = model.nodes[0]
  assert_true(
    try {
      ignore(length(model, 0))
      false
    } catch {
      InvalidModel(_) => true
      _ => false
    },
  )
}
