///|
fn near(actual : Double, target : Double, tolerance : Double) -> Unit raise {
  assert_true(
    finite(actual) &&
    (actual - target).abs() <= tolerance * (1.0 + target.abs()),
    msg="actual \{actual}, expected \{target}",
  )
}

///|
fn example(
  truss~ : Bool = false,
  rho~ : Double = 0.0,
  hinge_a~ : Bool = false,
  hinge_b~ : Bool = false,
  restraints~ : Array[Int32] = [0, 1, 2],
) -> @frame.Model {
  {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 2.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        e: 32.0,
        area: 2.0,
        inertia: 1.0,
        density: rho,
        truss,
        release_a: hinge_a,
        release_b: hinge_b,
      },
    ],
    supports: restraints.map(dof => @frame.Support::{ dof, value: 0.0, }),
    springs: [],
  }
}

///|
fn oscillator() -> System raise {
  prepare(example(truss=true, restraints=[0, 1, 4]), nodal=[
    0.0, 0.0, 0.0, 2.0, 0.0, 0.0,
  ])
}

///|
test "axial oscillator and grounded base participation use physical units" {
  let s = oscillator()
  assert_eq(s.dimension(), 1)
  let modes = s.modes(5)
  assert_eq(modes.length(), 1)
  near(modes[0].omega, 4.0, 1.0e-13)
  near(modes[0].frequency_hz, 2.0 / @math.PI, 1.0e-13)
  near(modes[0].shape[3], 1.0 / 2.0.sqrt(), 1.0e-13)
  near(modes[0].effective_x, 2.0, 1.0e-13)
  near(modes[0].effective_y, 0.0, 1.0e-13)
  near(modes[0].residual, 0.0, 1.0e-12)
}

///|
test "consistent mass includes overlap with fixed basis when base accelerates" {
  let s = prepare(example(truss=true, rho=1.5, restraints=[0, 1, 4]))
  let (mx, my) = s.total_mass()
  near(mx, 6.0, 1.0e-13)
  near(my, 6.0, 1.0e-13)
  near(s.modes(1)[0].effective_x, 4.5, 1.0e-13)
  let r = s.history({
    dt: 0.01,
    alpha: 0.0,
    beta: 0.0,
    loads: [],
    base_x: [2.0, 2.0],
    base_y: [],
    probes: [0, 3],
  })
  near(r.traces[0].absolute_acceleration[0], 2.0, 1.0e-13)
  near(r.traces[1].acceleration[0], -3.0, 1.0e-13)
  near(r.traces[1].absolute_acceleration[0], -1.0, 1.0e-13)
}

///|
test "massless cantilever rotation is recovered in both modes and sweeps" {
  let s = prepare(example(), nodal=[0.0, 0.0, 0.0, 0.0, 3.0, 0.0])
  assert_true(s.condensed_dofs() == [3, 5])
  let mode = s.modes(1)[0]
  near(mode.omega, 2.0, 1.0e-13)
  near(mode.shape[5] / mode.shape[4], 0.75, 1.0e-13)
  let h = s.harmonic({
      alpha: 0.0,
      beta: 0.0,
      frequencies_hz: [0.0],
      loads: [{ dof: 4, value: -12.0, }],
      probes: [4, 5],
    })[0]
  near(h.real[0], -1.0, 1.0e-12)
  near(h.real[1], -0.75, 1.0e-12)
}

///|
test "double hinge carries two internal vibration coordinates even on fixed nodes" {
  let s = prepare(
    example(rho=2.0, hinge_a=true, hinge_b=true, restraints=[0, 1, 3, 4]),
  )
  assert_true(s.hinge_ends() == [0, 1])
  let modes = s.modes(5)
  assert_eq(modes.length(), 2)
  near(modes[0].omega, 60.0.sqrt(), 1.0e-11)
  near(modes[1].omega, 1260.0.sqrt(), 1.0e-11)
  assert_true(modes[0].shape == Array::make(6, 0.0))
  near(modes[0].hinge_rotations[0], -modes[0].hinge_rotations[1], 1.0e-12)
  near(modes[0].effective_y, 8.0 * 5.0 / 6.0, 1.0e-11)
}

///|
test "free tip end release keeps the bending eigenvalues of a cantilever" {
  let a = prepare(example(rho=1.0)).modes(3)
  let b = prepare(example(rho=1.0, hinge_b=true)).modes(3)
  for k in 0..<3 {
    near(a[k].frequency_hz, b[k].frequency_hz, 1.0e-10)
    near(a[k].shape[5].abs(), b[k].hinge_rotations[0].abs(), 1.0e-10)
    near(b[k].shape[5], 0.0, 1.0e-12)
  }
}

///|
test "Newmark step force matches the undamped analytic solution under refinement" {
  let s = oscillator()
  let path = fn(n : Int32) -> Double raise {
    let response = s.history({
      dt: 1.0 / n.to_double(),
      alpha: 0.0,
      beta: 0.0,
      loads: [{ dof: 3, values: Array::make(n + 1, 8.0), }],
      base_x: [],
      base_y: [],
      probes: [3],
    })
    near(response.max_balance_error, 0.0, 1.0e-11)
    near(response.traces[0].acceleration[0], 4.0, 1.0e-13)
    (response.traces[0].displacement[n] - 0.25 * (1.0 - @math.cos(4.0))).abs()
  }
  let e1 = path(50)
  let e2 = path(100)
  assert_true(e2 < 0.00011 && e1 / e2 > 3.95 && e1 / e2 < 4.05)
}

///|
test "Rayleigh calibration and resonance of a damped oscillator" {
  let (alpha, beta) = fit_rayleigh(10.0, 0.05, 1.0, 0.02)
  for (hz, target) in [(1.0, 0.02), (10.0, 0.05)] {
    let w = 2.0 * @math.PI * hz
    near(0.5 * (alpha / w + beta * w), target, 1.0e-12)
  }
  let f = 2.0 / @math.PI
  let s = oscillator()
  let probe : SweepInput = {
    alpha: 0.2,
    beta: 0.0,
    loads: [{ dof: 3, value: 1.6, }],
    probes: [3],
    frequencies_hz: [f],
  }
  let h = s.harmonic(probe)[0]
  near(h.imag[0], -1.0, 1.0e-12)
  near(h.phases[0], -@math.PI / 2.0, 1.0e-12)
  assert_true(
    (Some(s.harmonic({ ..probe, alpha: 0.0, })) catch { _ => None }) is None,
  )
  assert_true(
    (Some(fit_rayleigh(1.0, 0.02, 1.0, 0.02)) catch { _ => None }) is None,
  )
}

///|
test "invalid mass, mismatched clocks, massless forcing and invalid probes fail" {
  assert_true((Some(prepare(example())) catch { _ => None }) is None)
  assert_true(
    (Some(prepare(example(), nodal=[1.0, 2.0])) catch { _ => None }) is None,
  )
  let s = prepare(example(), nodal=[0.0, 0.0, 0.0, 0.0, 3.0, 0.0])
  let bad : HistoryInput = {
    dt: 0.1,
    alpha: 0.0,
    beta: 0.0,
    loads: [{ dof: 5, values: [1.0, 1.0], }],
    base_x: [],
    base_y: [],
    probes: [4],
  }
  assert_true((Some(s.history(bad)) catch { _ => None }) is None)
  let good = { ..bad, loads: [], base_y: [1.0, 1.0], }
  assert_true((Some(s.history(good)) catch { _ => None }) is Some(_))
  assert_true(
    (Some(s.history({ ..good, base_x: [1.0, 2.0, 3.0], })) catch { _ => None })
    is None,
  )
  assert_true(
    (Some(s.history({ ..good, probes: [4, 4], })) catch { _ => None }) is None,
  )
  assert_true(
    (Some(s.history({ ..good, dt: 0.0, })) catch { _ => None }) is None,
  )
}
