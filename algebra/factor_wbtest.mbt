///|
test "a skyline solve is reusable across loads with mixed physical units" {
  let a = [4.0e-12, 2.0, 0.0, 2.0, 4.0e12, -1.0e6, 0.0, -1.0e6, 3.0]
  let f = factor(a, 3)
  for x in [[5.0e6, 1.0e-6, 4.0], [-1.0e6, 2.0e-6, 1.0]] {
    let b = matvec(a, x, 3)
    let solved = f.solve(b)
    for i in 0..<3 {
      assert_true((solved[i] / x[i] - 1.0).abs() < 1.0e-12)
    }
  }
  assert_eq(factor([], 0).solve([]).length(), 0)
  assert_eq(dot([1.0e20, 1.0, -1.0e20], [1.0, 1.0, 1.0]), 1.0)
}

///|
test "reject a mechanism and inconsistent matrix triangles" {
  assert_true(
    (Some(factor([1.0, 1.0, 1.0, 1.0], 2)) catch { _ => None }) is None,
  )
  assert_true(
    (Some(factor([1.0, 2.0, 0.0, 1.0], 2)) catch { _ => None }) is None,
  )
  assert_true((Some(factor([1.0 / 0.0], 1)) catch { _ => None }) is None)
}

///|
test "nondiagonal mass produces M-orthonormal vectors and small residuals" {
  let k = [5.0, -3.0, 0.0, -3.0, 7.0, -3.0, 0.0, -3.0, 5.0]
  let m = [2.0, 0.25, 0.0, 0.25, 4.0, 0.25, 0.0, 0.25, 2.0]
  let out = generalized_eigen(k, m, 3)
  let cols = Array::makei(3, j => Array::makei(3, i => out.vectors[3 * i + j]))
  for i in 0..<3 {
    let a = matvec(k, cols[i], 3)
    let b = matvec(m, cols[i], 3)
    for j in 0..<3 {
      assert_true((a[j] - b[j] * out.values[i]).abs() < 1.0e-12)
      let target = if i == j { 1.0 } else { 0.0 }
      assert_true((dot(cols[j], b) - target).abs() < 1.0e-12)
    }
  }
  assert_true(out.values[0] < out.values[1] && out.values[1] < out.values[2])
}

///|
test "degenerate eigenspaces, opposite signs and extreme magnitudes" {
  let z = symmetric_eigen([0.0, 0.0, 0.0, 0.0], 2)
  assert_eq(z.values[1], 0.0)
  let mode = symmetric_eigen([0.0, 1.0e300, 1.0e300, 0.0], 2)
  assert_eq(mode.values[0], -1.0e300)
  assert_eq(mode.values[1], 1.0e300)
  assert_true(
    (Some(generalized_eigen([1.0], [0.0], 1)) catch { _ => None }) is None,
  )
}
