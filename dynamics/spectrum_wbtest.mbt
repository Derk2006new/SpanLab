///|
test "rigid spectrum and undamped unit step recover exact sampled extrema" {
  let input : SpectrumInput = {
    dt: 0.125,
    acceleration: Array::make(9, 1.0),
    periods: [0.0, 1.0],
    damping: 0.0,
    subdivisions: 2,
  }
  let result = spectrum(input)
  near(result[0].absolute_acceleration, 1.0, 1.0e-15)
  near(result[0].displacement, 0.0, 1.0e-15)
  near(result[1].absolute_acceleration, 2.0, 1.0e-12)
  near(result[1].pseudo_acceleration, 2.0, 1.0e-12)
  near(result[1].velocity, 1.0 / (2.0 * @math.PI), 1.0e-12)
  near(result[1].displacement_time, 0.5, 1.0e-15)
  near(result[1].displacement, 1.0 / (2.0 * @math.PI * @math.PI), 1.0e-12)
  let too_coarse = { ..input, periods: [0.125], }
  assert_true((Some(spectrum(too_coarse)) catch { _ => None }) is None)
}

///|
test "critical damping is finite and distinct from pseudo acceleration" {
  let result = spectrum({
      dt: 0.1,
      acceleration: [1.0, 1.0, 1.0],
      periods: [2.0 * @math.PI],
      damping: 1.0,
      subdivisions: 4,
    })[0]
  near(result.displacement, 1.0 - 1.2 * @math.exp(-0.2), 1.0e-12)
  near(result.absolute_acceleration, 1.0 - 0.8 * @math.exp(-0.2), 1.0e-12)
  near(result.velocity, 0.2 * @math.exp(-0.2), 1.0e-12)
}
