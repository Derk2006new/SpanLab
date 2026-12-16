///|
pub(all) suberror IdentificationError {
  InvalidReading(String)
  NotObservable(String)
  BadFit(String)
}

///|
fn finite(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
fn checked(x : Double) -> Double raise Error {
  guard finite(x) else { raise BadFit("unrepresentable least-squares result") }
  x
}

///|
/// Columns are stored in separate arrays so a pivot is a pointer swap.
/// Each column has a leading upper triangular part and a trailing Householder vector.
priv struct QR {
  columns : Array[Array[Double]]
  permutation : Array[Int32]
  scales : Array[Double]
  tau : Array[Double]
  rows : Int32
  rank_ratio : Double
}

///|
fn tail_norm(a : Array[Double], start : Int32) -> Double raise Error {
  let mut scale = 0.0
  let mut ss = 1.0
  for i in start..<a.length() {
    let v = a[i].abs()
    if v == 0.0 {
      continue
    }
    if v > scale {
      let ratio = scale / v
      ss = 1.0 + ss * ratio * ratio
      scale = v
    } else {
      let ratio = v / scale
      ss += ratio * ratio
    }
  }
  checked(scale * ss.sqrt())
}

///|
/// H = I - tau v vᵀ, v[k]=1 and the tail below the diagonal is v[k+1..].
fn reflect(
  col : Array[Double],
  k : Int32,
  tau : Double,
  b : Array[Double],
) -> Unit {
  let mut inner = b[k]
  for i in (k + 1)..<b.length() {
    inner += col[i] * b[i]
  }
  let weight = tau * inner
  b[k] -= weight
  for i in (k + 1)..<b.length() {
    b[i] -= weight * col[i]
  }
}

///|
fn decomposition(
  design : Array[Array[Double]],
  names : Array[String],
) -> QR raise Error {
  let n = design.length()
  let m = design[0].length()
  let columns = design.map(a => a.copy())
  let scales = Array::make(n, 0.0)
  let permutation = Array::makei(n, i => i)
  let tau = Array::make(n, 0.0)
  for j in 0..<n {
    let norm = tail_norm(columns[j], 0)
    guard norm > 0.0 else {
      raise NotObservable("no sensor response for case " + names[j])
    }
    scales[j] = norm
    for i in 0..<m {
      columns[j][i] /= norm
    }
  }
  let mut smallest = 1.0
  for k in 0..<n {
    let mut pivot = k
    let mut largest = 0.0
    for j in k..<n {
      let norm = tail_norm(columns[j], k)
      if norm > largest {
        largest = norm
        pivot = j
      }
    }
    guard largest > 1.0e-11 else {
      raise NotObservable(
        "dependent sensor signatures near load case " +
        names[permutation[pivot]],
      )
    }
    smallest = smallest.min(largest)
    if k != pivot {
      let temp = columns[k]
      columns[k] = columns[pivot]
      columns[pivot] = temp
      let idx = permutation[k]
      permutation[k] = permutation[pivot]
      permutation[pivot] = idx
    }
    let col = columns[k]
    let diagonal = if col[k] < 0.0 { largest } else { -largest }
    let head = col[k] - diagonal
    tau[k] = 1.0 - col[k] / diagonal
    col[k] = diagonal
    for i in (k + 1)..<m {
      col[i] /= head
    }
    for j in (k + 1)..<n {
      reflect(col, k, tau[k], columns[j])
    }
  }
  { columns, permutation, scales, tau, rows: m, rank_ratio: smallest, }
}

///|
fn QR::backsolve(
  self : QR,
  upper_rhs : Array[Double],
) -> Array[Double] raise Error {
  let n = self.columns.length()
  let out = Array::make(n, 0.0)
  let temp = upper_rhs.copy()
  for j = n - 1; j >= 0; j = j - 1 {
    let col = self.columns[j]
    let v = checked(temp[j] / col[j])
    let original = self.permutation[j]
    out[original] = checked(v / self.scales[original])
    for i in 0..<j {
      temp[i] -= v * col[i]
    }
  }
  out
}

///|
fn QR::solve(self : QR, weighted : Array[Double]) -> Array[Double] raise Error {
  let y = weighted.copy()
  for i in 0..<self.columns.length() {
    reflect(self.columns[i], i, self.tau[i], y)
  }
  self.backsolve(y)
}

///|
/// C = P' R^-1 R^-T P in the original ordering and unscaled units.
/// With known independent sensor deviations, no residual variance fit
/// is required; square systems also have meaningful uncertainty bounds.
fn QR::covariance(self : QR) -> Array[Array[Double]] raise Error {
  let n = self.columns.length()
  let covariance = Array::makei(n, _ => Array::make(n, 0.0))
  for j in 0..<n {
    let rhs = Array::make(n, 0.0)
    rhs[j] = 1.0
    let x = self.backsolve(rhs)
    for r in 0..<n {
      for c in 0..<(r + 1) {
        let value = checked(covariance[r][c] + x[r] * x[c])
        covariance[r][c] = value
        covariance[c][r] = value
      }
    }
  }
  covariance
}

///|
/// Diagonal of the projection onto the first n columns of Q. We apply
/// reflectors in reverse order instead of materializing a square Q.
fn QR::leverage(self : QR) -> Array[Double] raise Error {
  let h = Array::make(self.rows, 0.0)
  let n = self.columns.length()
  for k in 0..<n {
    let unit = Array::make(self.rows, 0.0)
    unit[k] = 1.0
    for j = n - 1; j >= 0; j = j - 1 {
      reflect(self.columns[j], j, self.tau[j], unit)
    }
    for i, x in unit {
      h[i] = checked(h[i] + x * x).min(1.0)
    }
  }
  h
}
