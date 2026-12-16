///|
/// Avoid squaring a large ratio in the tangent of the Jacobi angle.
fn tangent(app : Double, aqq : Double, apq : Double) -> Double {
  let gap = (aqq - app) * 0.5
  if gap == 0.0 {
    return 1.0
  }
  if gap.abs() > apq.abs() {
    let r = apq / gap
    return r / (1.0 + (1.0 + r * r).sqrt())
  }
  let r = gap / apq
  let mag = (1.0 + r * r).sqrt()
  if r < 0.0 {
    -1.0 / (mag - r)
  } else {
    1.0 / (mag + r)
  }
}

///|
fn normalize_sign(q : Array[Double], n : Int32, col : Int32) -> Unit {
  let mut peak = 0.0
  for i in 0..<n {
    let x = q[i * n + col]
    if x.abs() > peak.abs() {
      peak = x
    }
  }
  if peak < 0.0 {
    for i in 0..<n {
      q[i * n + col] = -q[i * n + col]
    }
  }
}

///|
/// Cyclic plane rotations. Vectors are kept as columns throughout, including
/// the final sort. A relative stopping criterion preserves soft modes in a
/// matrix with both flexural and very stiff axial directions.
pub fn symmetric_eigen(a : Array[Double], n : Int32) -> Eigen raise Error {
  guard n > 0 && n <= 384 else {
    raise InvalidMatrix("eigensolver order must be 1..384")
  }
  checked_symmetric(a, n)
  let mut scale = 0.0
  for v in a {
    scale = scale.max(v.abs())
  }
  if scale == 0.0 {
    scale = 1.0
  }
  let h = a.map(v => v / scale)
  let q = Array::make(n * n, 0.0)
  for i in 0..<n {
    q[i * n + i] = 1.0
  }
  let mut converged = false
  for _ in 0..<80 {
    let mut changed = false
    for p in 0..<n {
      let rp = p * n
      for j in (p + 1)..<n {
        let rj = j * n
        let z = h[rp + j]
        let x = h[rp + p]
        let y = h[rj + j]
        let threshold = 3.0e-16 * x.abs().sqrt() * y.abs().sqrt()
        if z.abs() <= threshold || z == 0.0 {
          continue
        }
        let t = tangent(x, y, z)
        let c = 1.0 / (1.0 + t * t).sqrt()
        let s = t * c
        changed = true
        h[rp + p] = x - t * z
        h[rj + j] = y + t * z
        h[rp + j] = 0.0
        h[rj + p] = 0.0
        for k in 0..<n {
          let rk = k * n
          if k != p && k != j {
            let u = h[rk + p]
            let v = h[rk + j]
            let u1 = c * u - s * v
            let v1 = s * u + c * v
            h[rk + p] = u1
            h[rp + k] = u1
            h[rk + j] = v1
            h[rj + k] = v1
          }
          let u = q[rk + p]
          let v = q[rk + j]
          q[rk + p] = c * u - s * v
          q[rk + j] = s * u + c * v
        }
      }
    }
    if !changed {
      converged = true
      break
    }
  }
  guard converged else {
    raise PrecisionLoss("Jacobi iteration did not converge")
  }
  let values = Array::make(n, 0.0)
  for i in 0..<n {
    values[i] = safe(h[i * n + i] * scale)
  }
  for i in 0..<n {
    let mut at = i
    for j in (i + 1)..<n {
      if values[j] < values[at] {
        at = j
      }
    }
    if at != i {
      let tmp = values[i]
      values[i] = values[at]
      values[at] = tmp
      for k in 0..<n {
        let tmp = q[k * n + i]
        q[k * n + i] = q[k * n + at]
        q[k * n + at] = tmp
      }
    }
    normalize_sign(q, n, i)
  }
  { values, vectors: q, }
}

///|
/// Solve Kφ = λMφ for a symmetric stiffness and positive definite mass.
/// M = B Bᵀ. Solve two triangular systems per column to construct
/// B⁻¹ K B⁻ᵀ. No explicit matrix inverse or nonsymmetric eigensolve is used.
pub fn generalized_eigen(
  k : Array[Double],
  m : Array[Double],
  n : Int32,
) -> Eigen raise Error {
  guard n > 0 && n <= 384 else {
    raise InvalidMatrix("generalized eigenproblem order must be 1..384")
  }
  checked_symmetric(k, n)
  let mass = factor(m, n)
  let h = Array::make(n * n, 0.0)
  for j in 0..<n {
    let col = mass.forward(Array::makei(n, i => k[i * n + j]))
    for i in 0..<n {
      h[i * n + j] = col[i]
    }
  }
  for i in 0..<n {
    let row = mass.forward(Array::makei(n, j => h[i * n + j]))
    for j in 0..<n {
      h[i * n + j] = row[j]
    }
  }
  for i in 0..<n {
    for j in 0..<i {
      let v = h[i * n + j] * 0.5 + h[j * n + i] * 0.5
      h[i * n + j] = v
      h[j * n + i] = v
    }
  }
  let out = symmetric_eigen(h, n)
  for j in 0..<n {
    let col = mass.backward(Array::makei(n, i => out.vectors[i * n + j]))
    for i in 0..<n {
      out.vectors[i * n + j] = col[i]
    }
    normalize_sign(out.vectors, n, j)
  }
  out
}
