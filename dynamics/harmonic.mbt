///|
/// Invert each modal denominator without squaring a potentially large
/// dynamic stiffness. At an undamped resonant frequency the steady-state
/// solution is not unique, even when the excitation is orthogonal.
fn modal_response(
  eig : Double,
  omega : Double,
  alpha : Double,
  beta : Double,
  force : Double,
) -> (Double, Double) raise DynamicError {
  let square = omega * omega
  let real = eig - square
  let imag = omega * (alpha + beta * eig)
  let scale = real.abs().max(imag.abs())
  guard finite(square) && finite(imag) else {
    raise DynamicNumerical("harmonic denominator overflow")
  }
  guard scale > 0.0 && !(imag == 0.0 && real.abs() <= 1.0e-12 * eig.max(square)) else {
    raise InvalidExcitation(
      "steady response at an undamped modal pole is undefined",
    )
  }
  let a = real / scale
  let b = imag / scale
  let gain = force / scale / (a * a + b * b)
  guard finite(gain) else {
    raise DynamicNumerical("harmonic response overflow")
  }
  (gain * a, -gain * b)
}

///|
/// Steady-state phasor sweep. All modes are retained. The projection of
/// the fixed spatial forcing only has to be computed once per sweep.
pub fn System::harmonic(
  self : System,
  input : SweepInput,
) -> Array[Harmonic] raise {
  damping_valid(input.alpha, input.beta)
  self.check_probes(input.probes)
  let p = input.probes.length()
  let n = self.dimension()
  let count = input.frequencies_hz.length()
  guard count > 0 &&
    count <= 65536 &&
    p * count <= 1048576 &&
    n.to_int64() * p.to_int64() * count.to_int64() <= 100000000L else {
    raise DynamicLimit("empty or oversized frequency sweep")
  }
  guard !input.loads.is_empty() && input.loads.length() <= 4096 else {
    raise InvalidExcitation("supply 1 to 4096 harmonic loads")
  }
  let rhs = Array::make(n, 0.0)
  for load in input.loads {
    let i = self.actuator(load.dof)
    rhs[i] += load.value
  }
  guard valid(rhs) else { raise InvalidExcitation("invalid external force") }
  for f in input.frequencies_hz {
    guard finite(f) && f >= 0.0 else {
      raise InvalidExcitation("frequency must be finite and nonnegative")
    }
  }
  let eig = self.eigensystem()
  let modal_force = Array::make(n, 0.0)
  let projection = Array::make(n * p, 0.0)
  for j in 0..<n {
    let v = Array::makei(n, i => eig.vectors[i * n + j])
    modal_force[j] = @algebra.dot(v, rhs)
    for k, d in input.probes {
      projection[j * p + k] = self.component(d, v)
    }
  }
  let output = []
  for frequency_hz in input.frequencies_hz {
    let omega = 2.0 * @math.PI * frequency_hz
    let real = Array::make(p, 0.0)
    let imag = Array::make(p, 0.0)
    for j in 0..<n {
      let (u, v) = modal_response(
        eig.values[j],
        omega,
        input.alpha,
        input.beta,
        modal_force[j],
      )
      for k in 0..<p {
        let coeff = projection[j * p + k]
        real[k] += coeff * u
        imag[k] += coeff * v
      }
    }
    let amplitudes = Array::makei(p, i => @math.hypot(real[i], imag[i]))
    let phases = Array::makei(p, i => {
      if amplitudes[i] == 0.0 {
        0.0
      } else {
        @math.atan2(imag[i], real[i])
      }
    })
    check_numeric(real)
    check_numeric(imag)
    check_numeric(amplitudes)
    check_numeric(phases)
    output.push(Harmonic::{ frequency_hz, real, imag, amplitudes, phases, })
  }
  output
}
