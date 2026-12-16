///|
/// Evaluate a nodal or internal component. Public probes use node indices
/// only. The extra coordinates carry exact released-end rotation.
fn System::component(self : System, dof : Int32, x : Array[Double]) -> Double {
  let off = dof * self.dimension()
  let mut result = 0.0
  for j, q in x {
    result += self.lifting[off + j] * q
  }
  result
}

///|
fn System::eigensystem(self : System) -> @algebra.Eigen raise {
  let eig = @algebra.generalized_eigen(self.k, self.m, self.dimension())
  for x in eig.values {
    guard finite(x) && x > 0.0 else {
      raise DynamicNumerical("nonpositive or unrepresentable eigenvalue")
    }
  }
  eig
}

///|
/// Normwise eigen-equilibrium test in inertial coordinates. Both norms
/// are scaled by max(|K phi|, |lambda M phi|) for the current mode.
fn System::residual(
  self : System,
  vector : Array[Double],
  value : Double,
) -> Double raise {
  let kx = @algebra.matvec(self.k, vector, vector.length())
  let mx = @algebra.matvec(self.m, vector, vector.length())
  let mut top = 0.0
  let mut bottom = 0.0
  for i, v in kx {
    let rhs = mx[i] * value
    guard finite(rhs) else {
      raise DynamicNumerical("mass-weighted response overflow")
    }
    top = top.max((v - rhs).abs())
    bottom = bottom.max(v.abs()).max(rhs.abs())
  }
  guard bottom > 0.0 && finite(top) else {
    raise DynamicNumerical("could not verify modal equilibrium")
  }
  top / bottom
}

///|
fn leading_sign(a : Array[Double], b : Array[Double]) -> Double {
  let mut peak = 0.0
  for v in a {
    if v.abs() > peak.abs() {
      peak = v
    }
  }
  for v in b {
    if v.abs() > peak.abs() {
      peak = v
    }
  }
  if peak < 0.0 {
    -1.0
  } else {
    1.0
  }
}

///|
/// Return at most count positive-frequency modes in ascending order.
/// Participation is computed against M_full*r (rigid translation of
/// the base and all nodes). Cumulative quantities are masses, not ratios.
pub fn System::modes(self : System, count : Int32) -> Array[Mode] raise {
  guard count > 0 else { raise ParameterError("mode count must be positive") }
  let n = self.dimension()
  let eig = self.eigensystem()
  let result = []
  let mut cumulative_x = 0.0
  let mut cumulative_y = 0.0
  for j in 0..<count.min(n) {
    let vec = Array::makei(n, i => eig.vectors[i * n + j])
    let shape = Array::makei(self.physical, i => self.component(i, vec))
    let hinge_rotations = Array::makei(self.hinges.length(), i => {
      self.component(self.physical + i, vec)
    })
    check_numeric(shape)
    check_numeric(hinge_rotations)
    let sign = leading_sign(shape, hinge_rotations)
    if sign < 0.0 {
      for i, v in shape {
        shape[i] = -v
      }
      for i, v in hinge_rotations {
        hinge_rotations[i] = -v
      }
    }
    let participation_x = sign * @algebra.dot(vec, self.bx)
    let participation_y = sign * @algebra.dot(vec, self.by)
    let effective_x = participation_x * participation_x
    let effective_y = participation_y * participation_y
    cumulative_x += effective_x
    cumulative_y += effective_y
    check_numeric([cumulative_x, cumulative_y])
    let omega = eig.values[j].sqrt()
    let residual = self.residual(vec, eig.values[j])
    result.push(Mode::{
      frequency_hz: omega / (2.0 * @math.PI),
      omega,
      shape,
      hinge_rotations,
      participation_x,
      participation_y,
      effective_x,
      effective_y,
      cumulative_x,
      cumulative_y,
      residual,
    })
  }
  result
}

///|
fn damping_valid(alpha : Double, beta : Double) -> Unit raise DynamicError {
  guard finite(alpha) && finite(beta) && alpha >= 0.0 && beta >= 0.0 else {
    raise ParameterError(
      "Rayleigh alpha and beta must be finite and nonnegative",
    )
  }
}

///|
/// Fit a nonnegative Rayleigh pair to two damping ratios at *cyclic*
/// frequencies in Hz. The two tuples may be supplied in either order.
pub fn fit_rayleigh(
  hz1 : Double,
  ratio1 : Double,
  hz2 : Double,
  ratio2 : Double,
) -> (Double, Double) raise {
  guard valid([hz1, hz2, ratio1, ratio2]) &&
    hz1 > 0.0 &&
    hz2 > 0.0 &&
    ratio1 >= 0.0 &&
    ratio2 >= 0.0 else {
    raise ParameterError("invalid frequencies or damping ratios")
  }
  let (f1, z1, f2, z2) = if hz1 < hz2 {
    (hz1, ratio1, hz2, ratio2)
  } else {
    (hz2, ratio2, hz1, ratio1)
  }
  let r = f1 / f2
  guard 1.0 - r > 1.0e-12 else {
    raise ParameterError("Rayleigh reference frequencies are indistinguishable")
  }
  let denom = (1.0 - r) * (1.0 + r)
  let alpha = 4.0 * @math.PI * f1 * (z1 - r * z2) / denom
  let beta = (z2 - r * z1) / (@math.PI * f2 * denom)
  damping_valid(alpha, beta)
  (alpha, beta)
}

///|
fn System::check_probes(
  self : System,
  probes : Array[Int32],
) -> Unit raise DynamicError {
  guard !probes.is_empty() && probes.length() <= self.physical else {
    raise InvalidExcitation("choose one or more unique nodal probes")
  }
  let seen = Array::make(self.physical, false)
  for d in probes {
    guard d >= 0 && d < self.physical && !seen[d] else {
      raise InvalidExcitation("duplicate probe or probe index out of range")
    }
    seen[d] = true
  }
}

///|
fn System::actuator(self : System, dof : Int32) -> Int32 raise DynamicError {
  for i, idx in self.active {
    if idx == dof && dof < self.physical {
      return i
    }
  }
  raise InvalidExcitation(
    "actuator must refer to a free nodal DOF with inertia",
  )
}
