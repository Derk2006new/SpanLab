///|
/// An estimate of the underlying response, excluding noise at a future sensor.
/// The response vector and covariance rows follow the order of the targets.
#derive(ToJson)
pub(all) struct Inference {
  fit : Fit
  targets : Array[@study.Probe]
  mean : Array[Double]
  standard_error : Array[Double]
  covariance : Array[Array[Double]]
}

///|
pub extend Inference with ToJson::{to_json}

///|
/// Re-evaluate the reconstructed physical load and propagate uncertainty to
/// unobserved sites. Build B from the same cases and model as the estimate.
/// Cov(y) = (B Cov(x)) B^T, including off-diagonal correlations.
pub fn infer(
  model : @frame.Model,
  cases : Array[@study.Case],
  probes : Array[@study.Probe],
  data : Array[Reading],
  targets : Array[@study.Probe],
  known~ : @frame.Load = @frame.empty_load(),
) -> Inference raise Error {
  guard targets.length() <= 256 else {
    raise InvalidReading("at most 256 prediction targets")
  }
  let plan = prepare(model, cases, probes, known~)
  let fit = plan.fit(data)
  if targets.is_empty() {
    return { fit, targets: [], mean: [], standard_error: [], covariance: [], }
  }
  let mean = @study.evaluate(model, fit.reconstructed, targets)
  let zero = @study.evaluate(model, @frame.empty_load(), targets)
  let basis = @study.envelope(model, plan.cases, [], targets)
  let b : Array[Array[Double]] = []
  let standard_error = []
  for i, offset in zero {
    let row = []
    for response in basis.values {
      row.push(checked(response[i] - offset))
    }
    let (_, sd) = fit.contrast(row)
    b.push(row)
    standard_error.push(sd)
  }
  let n = b.length()
  let covariance = Array::makei(n, _ => Array::make(n, 0.0))
  for i, row in b {
    let product = []
    for column in fit.covariance {
      product.push(dot(row, column))
    }
    covariance[i][i] = checked(standard_error[i] * standard_error[i])
    for j in 0..<i {
      let value = dot(product, b[j])
      covariance[i][j] = value
      covariance[j][i] = value
    }
  }
  { fit, targets: targets.copy(), mean, standard_error, covariance, }
}

///|
/// Compensate cancellation where opposite reactions nearly balance.
fn dot(a : Array[Double], b : Array[Double]) -> Double raise Error {
  let mut value = 0.0
  let mut carry = 0.0
  for i, x in a {
    let addend = x * b[i] - carry
    let t = value + addend
    carry = t - value - addend
    value = t
  }
  checked(value)
}
