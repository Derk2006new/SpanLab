///|
fn specimen() -> @frame.Model {
  let m : @frame.Member = {
    a: 0,
    b: 1,
    e: 2.0e11,
    area: 0.05,
    inertia: 0.0005,
    density: 7850.0,
    truss: false,
    release_a: true,
    release_b: false,
  }
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 6.0, y: 0.0, }, { x: 12.0, y: 0.0, }],
    members: [m, { ..m, a: 1, b: 2, release_a: false, release_b: true, }],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 7, value: 0.0, },
    ],
    springs: [],
  }
}

///|
fn passage(reverse : Bool) -> Bridge raise Error {
  let path : Array[@study.Leg] = if reverse {
    [{ bar: 1, reverse: true, }, { bar: 0, reverse: true, }]
  } else {
    [{ bar: 0, reverse: false, }, { bar: 1, reverse: false, }]
  }
  prepare(specimen(), path, [{ offset: 0.0, weight: 10000.0, }], [4, 1], 4)
}

///|
test "Exact event times, reversed released beam, static midspan and free vibration" {
  let trial : Run = { speed: 30.0, dt: 0.002, damping: 0.01, tail: 0.2, }
  let a = passage(true).run(trial)
  let b = passage(false).run(trial)
  assert_true(a.time.contains(0.2) && a.time.contains(0.4))
  assert_true((a.indicators[0].static_peak.value + 0.0036).abs() < 1.0e-11)
  assert_true(a.indicators[1].amplification is None)
  for i, t in a.time {
    assert_true(
      (a.traces[0].displacement[i] - b.traces[0].displacement[i]).abs() <
      1.0e-10,
    )
    if t > 0.4 {
      assert_true(a.traces[0].quasi_static[i] == 0.0)
    }
  }
  assert_true(a.traces[0].displacement[a.time.length() - 1].abs() > 1.0e-9)
}

///|
test "Halving output interval retains joint and final displacements" {
  let bridge = passage(false)
  let trial : Run = { speed: 25.0, dt: 0.001, damping: 0.015, tail: 0.1, }
  let a = bridge.run(trial)
  let b = bridge.run({ ..trial, dt: 0.0001, })
  assert_true(
    (a.traces[0].displacement[a.time.length() - 1] -
    b.traces[0].displacement[b.time.length() - 1]).abs() <
    1.0e-11,
  )
  let survey = bridge.scan([trial, { ..trial, speed: 35.0, }])
  assert_true(survey.runs.length() == 2)
  assert_true((Some(bridge.scan([trial, trial])) catch { _ => None }) is None)
  let check = bridge.check_peaks(trial)
  assert_true(
    check.max_change[0] < 1.0e-6 && check.coarse.samples < check.fine.samples,
  )
}

///|
test "Closed-form undamped constant forcing transition" {
  let osc : Oscillator = { omega: 2.0, damping: 0.0, x: 0.0, y: 0.0, }
  let op = osc.transition(@math.PI / 4.0)
  ignore(
    osc.advance(
      op,
      { x0: 0.0, x1: 1.0, c0: 3.0, c1: 0.0, c2: 0.0, c3: 0.0, },
      -1.0,
      2.0,
    ),
  )
  assert_true((osc.x - 3.0).abs() < 1.0e-11 && (osc.y - 3.0).abs() < 1.0e-11)
}
