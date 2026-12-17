///|
test "Window peaks, aligned resampling and exact squared interpolation error" {
  let bridge = passage(false)
  let run : Run = { speed: 27.0, dt: 0.002, damping: 0.01, tail: 0.15, }
  let a = bridge.run(run)
  let b = bridge.run({ ..run, dt: 0.0002, })
  let same = a.compare(a)
  assert_true(same[0].rms_difference == 0.0 && same[1].relative_rms is None)
  let fine = a.compare(b)
  assert_true(fine[0].rms_difference < 1.0e-8)
  let finish = a.time[a.time.length() - 1]
  let p = a.window_peaks(0.0, finish)[0]
  let values = a.resample(4, [0.0, p.time, finish])
  assert_true((values[1] - p.value).abs() < 1.0e-12)
  assert_true(p.value.abs() >= a.indicators[0].signed_peak.abs() - 1.0e-13)
  let free = a.window_peaks(a.exit_time, finish)[0]
  assert_true(free.time >= a.exit_time && free.value.abs() > 1.0e-8)
}

///|
test "Separate spatial, modal and sampling changes through refinement" {
  let steps = convergence(
    specimen(),
    [{ bar: 0, reverse: false, }, { bar: 1, reverse: false, }],
    [{ offset: 0.0, weight: 10000.0, }],
    [4],
    30.0,
    0.02,
    0.1,
    [
      { divisions: 1, modes: 2, dt: 0.001, },
      { divisions: 2, modes: 2, dt: 0.001, },
      { divisions: 2, modes: 4, dt: 0.001, },
      { divisions: 2, modes: 4, dt: 0.0001, },
    ],
  )
  assert_true(
    steps[1].changed == "mesh" &&
    steps[2].changed == "modes" &&
    steps[3].changed == "sampling",
  )
  assert_true(steps[1].difference[0].static_peak_change.abs() < 1.0e-12)
  assert_true(steps[3].difference[0].rms_difference < 1.0e-9)
}
