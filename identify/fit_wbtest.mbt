///|
fn cantilever() -> @frame.Model {
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 3.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        area: 0.01,
        inertia: 0.0001,
        e: 2.0e11,
        density: 7800.0,
        truss: false,
        release_a: false,
        release_b: false,
      },
    ],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.01, },
      { dof: 2, value: 0.0, },
    ],
    springs: [],
  }
}

///|
fn basis_case(name : String, dof : Int32) -> @study.Case {
  let load = @frame.empty_load()
  load.nodal.push({ dof, value: -1000.0, })
  { name, load, }
}

///|
fn probe(name : String, kind : String, index : Int32) -> @study.Probe {
  { name, kind, index, x: 0.0, right: true, }
}

///|
test "Estimate missing loads with mixed sensor units, settlement and known action" {
  let m = cantilever()
  let cases = [basis_case("wind", 3), basis_case("gravity", 4)]
  let known = basis_case("dead", 4).load
  let probes = [
    probe("Ax", "reaction", 0),
    probe("Ay", "reaction", 1),
    probe("Tip", "displacement", 4),
  ]
  let readings : Array[Reading] = [
    { name: "Tip", value: 0.01 - 3000.0 * 9.0 / 2.0e7, sigma: 9.0 / 2.0e7, },
    { name: "Ax", value: -4000.0, sigma: 2.0, },
    { name: "Ay", value: 3000.0, sigma: 1.0, },
  ]
  let res = infer(
    m,
    cases,
    probes,
    readings,
    [probe("base", "reaction", 2), probe("vertical", "reaction", 1)],
    known~,
  )
  let fit = res.fit
  assert_true(fit.degrees_of_freedom == 1 && fit.chi_square < 1.0e-14)
  assert_true((fit.estimates[0].scale + 4.0).abs() < 1.0e-9)
  assert_true((fit.estimates[1].scale - 2.0).abs() < 1.0e-9)
  assert_true((res.mean[0] - 9000.0).abs() < 1.0e-7)
  assert_true((res.covariance[0][1] - 1.5).abs() < 1.0e-8)
  assert_true((res.covariance[0][0] - 4.5).abs() < 1.0e-8)
  assert_true(fit.sensors[0].deleted_prediction is None)
  assert_true((fit.sensors[2].leverage - 0.5).abs() < 1.0e-10)
}

///|
test "Dependent load signatures cannot determine separate loads" {
  let plan = prepare(cantilever(), [basis_case("P", 4), basis_case("Q", 4)], [
    probe("R", "reaction", 1),
    probe("M", "reaction", 2),
  ])
  let r : Array[Reading] = [
    { name: "R", value: 4.0, sigma: 1.0, },
    { name: "M", value: 12.0, sigma: 1.0, },
  ]
  assert_true(
    (Some(plan.fit(r)) catch {
      NotObservable(_) => None
      err => raise err
    })
    is None,
  )
  assert_true(
    (Some(plan.fit([r[0], r[0]])) catch {
      InvalidReading(_) => None
      err => raise err
    })
    is None,
  )
}
