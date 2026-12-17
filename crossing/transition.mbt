///|
/// Dimensionless state [omega^2 q, omega q', P, P_s, P_ss, P_sss].
/// The time s is local to one step, in [0,1]. P is the modal force for
/// a mass-normalized mode. Its fourth derivative vanishes between events.
priv struct Oscillator {
  omega : Double
  damping : Double
  mut x : Double
  mut y : Double
}

///|
fn matrix_product(a : Array[Double], b : Array[Double]) -> Array[Double] {
  let out = Array::make(36, 0.0)
  for i in 0..<6 {
    for k in 0..<6 {
      let v = a[i * 6 + k]
      if v == 0.0 {
        continue
      }
      for j in 0..<6 {
        out[i * 6 + j] += v * b[k * 6 + j]
      }
    }
  }
  out
}

///|
/// Compute the transition once per mode and event segment. No resonance
/// denominator or branch at critical damping is needed. Limiting the
/// operator norm before the Taylor expansion controls the truncation error.
fn Oscillator::transition(
  self : Oscillator,
  dt : Double,
) -> Array[Double] raise Error {
  let phase = number(dt * self.omega)
  guard phase > 0.0 else {
    raise BadCrossing("time increment lost at modal scale")
  }
  let bound = number(phase * (2.0 + 2.0 * self.damping)).max(1.0)
  let mut depth = 0
  let mut scale = 1.0
  while bound * scale > 0.25 {
    depth += 1
    scale *= 0.5
  }
  let a = Array::make(36, 0.0)
  a[1] = phase * scale
  a[6] = -phase * scale
  a[7] = -2.0 * self.damping * phase * scale
  a[8] = phase * scale
  a[15] = scale
  a[22] = scale
  a[29] = scale
  let mut out = Array::makei(36, i => if i % 7 == 0 { 1.0 } else { 0.0 })
  let mut term = out.copy()
  for order in 1..<=16 {
    term = matrix_product(term, a)
    for i in 0..<36 {
      term[i] /= order.to_double()
      out[i] += term[i]
    }
  }
  for _ in 0..<depth {
    out = matrix_product(out, out)
  }
  out
}

///|
/// Re-evaluate the polynomial jet at every substep, so accumulated
/// roundoff in the excitation cannot drift across an event boundary.
fn Oscillator::advance(
  self : Oscillator,
  op : Array[Double],
  p : @study.Cubic,
  t : Double,
  h : Double,
) -> Double raise Error {
  let f = ((p.c3 * t + p.c2) * t + p.c1) * t + p.c0
  let df = ((3.0 * p.c3 * t + 2.0 * p.c2) * t + p.c1) * h
  let ddf = (6.0 * p.c3 * t + 2.0 * p.c2) * h * h
  let dddf = 6.0 * p.c3 * h * h * h
  let x = op[0] * self.x +
    op[1] * self.y +
    op[2] * f +
    op[3] * df +
    op[4] * ddf +
    op[5] * dddf
  let y = op[6] * self.x +
    op[7] * self.y +
    op[8] * f +
    op[9] * df +
    op[10] * ddf +
    op[11] * dddf
  self.x = number(x)
  self.y = number(y)
  number(f + df + 0.5 * ddf + dddf / 6.0)
}
