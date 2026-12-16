///|
pub(all) suberror MatrixError {
  InvalidMatrix(String)
  NotPositive(Int32)
  PrecisionLoss(String)
}

///|
pub(all) struct Eigen {
  values : Array[Double]
  vectors : Array[Double]
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn check_matrix(a : Array[Double], n : Int32) -> Unit raise Error {
  guard n >= 0 && n <= 2048 && a.length() == n * n else {
    raise InvalidMatrix("expected square matrix of order 0..2048")
  }
  for value in a {
    guard finite(value) else { raise InvalidMatrix("non-finite matrix entry") }
  }
}

///|
fn checked_symmetric(a : Array[Double], n : Int32) -> Unit raise Error {
  check_matrix(a, n)
  for i in 0..<n {
    for j in 0..<i {
      let x = a[i * n + j]
      let y = a[j * n + i]
      let norm = a[i * n + i].abs().sqrt() * a[j * n + j].abs().sqrt()
      let tolerance = 2.0e-12 * x.abs().max(y.abs()).max(norm)
      guard (x - y).abs() <= tolerance else {
        raise InvalidMatrix("asymmetric matrix at (\{i},\{j})")
      }
    }
  }
}

///|
fn check_vector(x : Array[Double], n : Int32) -> Unit raise Error {
  guard x.length() == n else {
    raise InvalidMatrix("vector dimension mismatch")
  }
  for v in x {
    guard finite(v) else { raise InvalidMatrix("non-finite vector entry") }
  }
}

///|
fn safe(x : Double) -> Double raise Error {
  guard finite(x) else { raise PrecisionLoss("non-finite arithmetic result") }
  x
}

///|
pub fn dot(a : Array[Double], b : Array[Double]) -> Double raise Error {
  let n = a.length()
  check_vector(a, n)
  check_vector(b, n)
  let mut total = 0.0
  let mut correction = 0.0
  for i in 0..<n {
    let term = a[i] * b[i]
    let next = total + term
    if total.abs() >= term.abs() {
      correction += total - next + term
    } else {
      correction += term - next + total
    }
    total = next
  }
  safe(total + correction)
}

///|
pub fn matvec(
  a : Array[Double],
  x : Array[Double],
  n : Int32,
) -> Array[Double] raise Error {
  check_matrix(a, n)
  check_vector(x, n)
  let y = Array::make(n, 0.0)
  for i in 0..<n {
    let mut sum = 0.0
    let mut c = 0.0
    for j in 0..<n {
      let add = a[i * n + j] * x[j] - c
      let next = sum + add
      c = next - sum - add
      sum = next
    }
    y[i] = safe(sum)
  }
  y
}

///|
/// Factorization of D A D = L Lᵀ for reusable solves. The diagonal scaling
/// keeps translation, rotation and masses of different units comparable.
pub struct Factor {
  priv n : Int32
  priv l : Array[Double]
  priv scale : Array[Double]
  priv first : Array[Int32]
  min_pivot : Double
}

///|
/// Cholesky with a row skyline. Zero-width systems represent fully prescribed
/// structures. A negative or numerically zero pivot identifies the reduced DOF.
pub fn factor(a : Array[Double], n : Int32) -> Factor raise Error {
  checked_symmetric(a, n)
  let l = Array::make(n * n, 0.0)
  let scale = Array::make(n, 0.0)
  let first = Array::makei(n, i => i)
  let mut minimum = 1.0
  for i in 0..<n {
    let diag = a[i * n + i]
    guard diag > 0.0 else { raise NotPositive(i) }
    scale[i] = safe(1.0 / diag.sqrt())
    for j in 0..<i {
      if a[i * n + j] != 0.0 {
        first[i] = j
        break
      }
    }
  }
  for i in 0..<n {
    let row = n * i
    for j in first[i]..<(i + 1) {
      let mut sum = if i == j { 1.0 } else { a[row + j] * scale[i] * scale[j] }
      let other = n * j
      for k in first[i].max(first[j])..<j {
        sum -= l[row + k] * l[other + k]
      }
      if i == j {
        guard sum > 2.0e-14 && finite(sum) else { raise NotPositive(i) }
        minimum = minimum.min(sum)
        l[row + i] = sum.sqrt()
      } else {
        l[row + j] = safe(sum / l[other + j])
      }
    }
  }
  { n, l, scale, first, min_pivot: minimum, }
}

///|
fn Factor::forward(
  self : Factor,
  b : Array[Double],
) -> Array[Double] raise Error {
  let n = self.n
  check_vector(b, n)
  let x = Array::make(n, 0.0)
  for i in 0..<n {
    let mut v = b[i] * self.scale[i]
    for j in self.first[i]..<i {
      v -= self.l[i * n + j] * x[j]
    }
    x[i] = safe(v / self.l[i * n + i])
  }
  x
}

///|
fn Factor::backward(
  self : Factor,
  b : Array[Double],
) -> Array[Double] raise Error {
  let n = self.n
  check_vector(b, n)
  let x = b.copy()
  for i = n - 1; i >= 0; i = i - 1 {
    let v = x[i] / self.l[i * n + i]
    for j in self.first[i]..<i {
      x[j] -= self.l[i * n + j] * v
    }
    x[i] = safe(v * self.scale[i])
  }
  x
}

///|
pub fn Factor::solve(
  self : Factor,
  b : Array[Double],
) -> Array[Double] raise Error {
  self.backward(self.forward(b))
}
