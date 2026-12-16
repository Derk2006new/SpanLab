///|
pub(all) struct Reading {
  name : String
  value : Double
  sigma : Double
} derive(FromJson, ToJson)

///|
pub extend Reading with ToJson::{to_json}

///|
pub extend Reading with @json.FromJson::{from_json}

///|
pub(all) struct Estimate {
  name : String
  scale : Double
  standard_error : Double
} derive(ToJson)

///|
pub extend Estimate with ToJson::{to_json}

///|
pub(all) struct Diagnostic {
  name : String
  measured : Double
  predicted : Double
  residual : Double
  standardized : Double
  leverage : Double
  deleted_prediction : Double?
} derive(ToJson)

///|
pub extend Diagnostic with ToJson::{to_json}

///|
pub(all) struct Fit {
  estimates : Array[Estimate]
  sensors : Array[Diagnostic]
  covariance : Array[Array[Double]]
  reconstructed : @frame.Load
  chi_square : Double
  degrees_of_freedom : Int32
  scaled_min_pivot : Double
} derive(ToJson)

///|
pub extend Fit with ToJson::{to_json}

///|
/// The baseline includes the prescribed displacement field exactly once.
/// Each column of the signature matrix contains response *increments*
/// relative to the settlement-only solution.
pub struct Instrumentation {
  priv cases : Array[@study.Case]
  priv sensors : Array[@study.Probe]
  priv known : @frame.Load
  priv origin : Array[Double]
  priv signatures : Array[Array[Double]]
}

///|
fn copy_load(l : @frame.Load) -> @frame.Load {
  {
    nodal: l.nodal.copy(),
    points: l.points.copy(),
    lines: l.lines.copy(),
    strains: l.strains.copy(),
  }
}

///|
pub fn prepare(
  model : @frame.Model,
  cases : Array[@study.Case],
  probes : Array[@study.Probe],
  known~ : @frame.Load = @frame.empty_load(),
) -> Instrumentation raise Error {
  guard cases.length() >= 1 &&
    cases.length() <= 64 &&
    probes.length() >= cases.length() &&
    probes.length() <= 1024 else {
    raise InvalidReading(
      "need 1..64 load patterns and at least as many sensors (max 1024)",
    )
  }
  let origin = @study.evaluate(model, known, probes)
  let zero = @study.evaluate(model, @frame.empty_load(), probes)
  let basis = @study.envelope(model, cases, [], probes)
  let signatures = []
  for values in basis.values {
    let column = []
    for i, v in values {
      column.push(checked(v - zero[i]))
    }
    signatures.push(column)
  }
  let snapshots : Array[@study.Case] = cases.map(c => {
    name: c.name,
    load: copy_load(c.load),
  })
  {
    cases: snapshots,
    sensors: probes.copy(),
    known: copy_load(known),
    origin,
    signatures,
  }
}

///|
fn Instrumentation::readings(
  self : Instrumentation,
  data : Array[Reading],
) -> Array[Reading] raise Error {
  guard data.length() == self.sensors.length() else {
    raise InvalidReading("one named reading required for every sensor")
  }
  let map : Map[String, Reading] = Map([])
  for r in data {
    guard finite(r.value) && r.sigma > 0.0 && finite(r.sigma) else {
      raise InvalidReading("invalid value or noise deviation for " + r.name)
    }
    guard !map.contains(r.name) else {
      raise InvalidReading("duplicate sensor: " + r.name)
    }
    map[r.name] = r
  }
  let ordered = []
  for p in self.sensors {
    guard map.get(p.name) is Some(r) else {
      raise InvalidReading("missing sensor: " + p.name)
    }
    ordered.push(r)
  }
  ordered
}

///|
fn Instrumentation::reconstruct(
  self : Instrumentation,
  scale : Array[Double],
) -> @frame.Load raise Error {
  let factors : Array[@study.Factor] = Array::makei(scale.length(), i => {
    source: self.cases[i].name,
    scale: scale[i],
  })
  let out = @study.combine(self.cases, factors)
  out.nodal.append(self.known.nodal)
  out.points.append(self.known.points)
  out.lines.append(self.known.lines)
  out.strains.append(self.known.strains)
  out
}

///|
/// Weighted least squares with diagonal covariance. A negative fitted
/// coefficient means the action is opposite to the supplied basis load.
pub fn Instrumentation::fit(
  self : Instrumentation,
  data : Array[Reading],
) -> Fit raise Error {
  let ordered = self.readings(data)
  let rhs = []
  for i, r in ordered {
    rhs.push(checked((r.value - self.origin[i]) / r.sigma))
  }
  let weighted = []
  for col in self.signatures {
    let row = []
    for i, v in col {
      row.push(checked(v / ordered[i].sigma))
    }
    weighted.push(row)
  }
  let qr = decomposition(weighted, self.cases.map(c => c.name))
  let scale = qr.solve(rhs)
  let covariance = qr.covariance()
  let h = qr.leverage()
  let estimates : Array[Estimate] = []
  for i, v in scale {
    let standard_error = covariance[i][i].sqrt()
    guard standard_error > 0.0 && finite(standard_error) else {
      raise BadFit("unrepresentable coefficient uncertainty")
    }
    estimates.push({ name: self.cases[i].name, scale: v, standard_error, })
  }
  let diagnostics : Array[Diagnostic] = []
  let mut chi_square = 0.0
  for i, r in ordered {
    let mut y = self.origin[i]
    for j, x in scale {
      y += self.signatures[j][i] * x
    }
    let residual = checked(r.value - y)
    let standardized = checked(residual / r.sigma)
    chi_square = checked(chi_square + standardized * standardized)
    let deleted_prediction = if 1.0 - h[i] > 1.0e-10 {
      Some(checked(r.value - residual / (1.0 - h[i])))
    } else {
      None
    }
    diagnostics.push({
      name: r.name,
      measured: r.value,
      predicted: y,
      residual,
      standardized,
      leverage: h[i],
      deleted_prediction,
    })
  }
  {
    estimates,
    sensors: diagnostics,
    covariance,
    reconstructed: self.reconstruct(scale),
    chi_square,
    degrees_of_freedom: ordered.length() - scale.length(),
    scaled_min_pivot: qr.rank_ratio,
  }
}

///|
/// A linear contrast on the estimated load factors with full covariance.
/// For example [1,-1] gives a load difference; the marginal errors alone
/// cannot predict the uncertainty of that difference.
pub fn Fit::contrast(
  self : Fit,
  weights : Array[Double],
) -> (Double, Double) raise Error {
  let n = self.estimates.length()
  guard weights.length() == n && self.covariance.length() == n else {
    raise InvalidReading("contrast needs one weight per load case")
  }
  let mut estimate = 0.0
  let mut variance = 0.0
  let mut scale = 0.0
  for i, w in weights {
    guard finite(w) && self.covariance[i].length() == n else {
      raise InvalidReading("invalid contrast or covariance")
    }
    estimate += w * self.estimates[i].scale
    for j, v in weights {
      let t = checked(self.covariance[i][j] * w * v)
      variance += t
      scale += t.abs()
    }
  }
  guard variance >= -1.0e-12 * scale else {
    raise BadFit("invalid contrast variance")
  }
  (checked(estimate), checked(variance.max(0.0).sqrt()))
}
