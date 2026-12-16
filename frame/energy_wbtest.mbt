///|
test "strain energy of a double-hinged distributed load lives entirely between the nodes" {
  let model = specimen([fixed(0), fixed(1), fixed(4)], pin_a=true, pin_b=true)
  let load = uniform_load(-9.0)
  let s = solve(model, load)
  let work = work_balance(model, load, s)
  let analytic = 9.0 * 9.0 * 1024.0 / (240.0 * 4000.0)
  near(work.strain_energy, analytic)
  near(work.bending_energy[0], analytic)
  near(work.axial_energy[0], 0.0)
  near(work.line_work, 2.0 * analytic)
  near(work.nodal_work, 0.0)
  near(work.defect, 0.0)
  near(work.relative_defect, 0.0)
}

///|
test "spring on a prescribed support is counted once in the work identity" {
  let model = specimen(
    [fixed(0), fixed(1), { dof: 3, value: 0.008, }, fixed(4)],
    truss=true,
  )
  model.springs.push({ dof: 3, k: 100.0, })
  let load = empty_load()
  load.strains.push({ bar: 0, value: 0.003, })
  let s = solve(model, load)
  let work = work_balance(model, load, s)
  near(work.support_work, (-6.0 + 0.8) * 0.008)
  near(work.initial_strain_work, -6.0 * 0.003 * 4.0)
  near(work.axial_energy[0], 6.0 * 6.0 * 4.0 / (2.0 * 6000.0))
  near(work.spring_energy, 0.5 * 100.0 * 0.008 * 0.008)
  near(work.relative_defect, 0.0)
}

///|
test "overlapping affine member loads, a hinge and settlement satisfy independent work balance" {
  let model = specimen(
    [fixed(0), fixed(1), fixed(2), { dof: 4, value: -0.04, }],
    pin_b=true,
  )
  model.springs.push({ dof: 3, k: 450.0, })
  let load = uniform_load(-5.0)
  load.lines.push({
    bar: 0,
    x0: 0.5,
    x1: 2.5,
    qx0: 4.0,
    qx1: -9.0,
    qy0: 11.0,
    qy1: -8.0,
  })
  load.lines.push({
    bar: 0,
    x0: 2.0,
    x1: 4.0,
    qx0: 0.0,
    qx1: 1.0,
    qy0: 3.0,
    qy1: -5.0,
  })
  load.points.push({ bar: 0, x: 1.25, px: 7.0, py: 4.0, })
  load.points.push({ bar: 0, x: 4.0, px: -2.5, py: 9.0, })
  load.strains.push({ bar: 0, value: 0.003, })
  load.nodal.push({ dof: 3, value: 7.5, })
  let s = solve(model, load)
  balanced(s)
  let work = work_balance(model, load, s)
  near(work.relative_defect, 0.0)
  assert_true(work.strain_energy > work.spring_energy)
  let contact = section(model, load, s, 0, 1.25)
  near(
    work.point_work,
    7.0 * contact.u + 4.0 * contact.v - 2.5 * s.displacements[3] - 9.0 * 0.04,
  )
  // A different case cannot be paired with the old displacement field.
  load.nodal.push({ dof: 3, value: 50.0, })
  let changed = work_balance(model, load, s)
  assert_true(changed.relative_defect > 0.01)
}

///|
test "a triangular cantilever has interior signed load extrema away from the midpoint" {
  let model = specimen([fixed(0), fixed(1), fixed(2)])
  let load = empty_load()
  load.lines.push({
    bar: 0,
    x0: 0.0,
    x1: 4.0,
    qx0: 1.0,
    qx1: -3.0,
    qy0: 3.0,
    qy1: -1.0,
  })
  let s = solve(model, load)
  let cuts = critical_sections(model, load, s, 0)
  assert_eq(cuts.length(), 5)
  near(cuts[1].x, 1.0)
  near(cuts[2].x, 2.0)
  near(cuts[2].value.shear, 0.0)
  near(cuts[3].x, 3.0)
  near(work_balance(model, load, s).relative_defect, 0.0)
}
