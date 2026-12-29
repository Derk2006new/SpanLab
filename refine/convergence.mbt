///|
#derive(ToJson)
pub(all) struct MeshLevel {
  divisions : Int32
  nodes : Int32
  elements : Int32
  dofs : Int32
  frequencies : Array[Double]
  residuals : Array[Double]
  changes : Array[Double?]
  shape_agreement : Array[Double?]
}

///|
pub extend MeshLevel with ToJson::{to_json}

///|
/// Modal assurance criterion on the *common original translations*.
/// Using the raw extended arrays would accidentally compare distinct
/// physical locations, and mixing rotations with lengths changes the norm
/// when a caller switches from metres to millimetres.
pub fn translation_mac(
  a : Array[Double],
  b : Array[Double],
  nodes : Int32,
) -> Double? raise Error {
  guard nodes > 0 &&
    nodes <= 512 &&
    a.length() >= nodes * 3 &&
    b.length() >= nodes * 3 else {
    raise ModeTracking("invalid shape or common node count")
  }
  let mut sa = 0.0
  let mut sb = 0.0
  for i in 0..<nodes {
    for d in 0..<2 {
      let x = a[3 * i + d]
      let y = b[3 * i + d]
      guard !x.is_nan() && !x.is_inf() && !y.is_nan() && !y.is_inf() else {
        raise ModeTracking("invalid modal component")
      }
      sa = sa.max(x.abs())
      sb = sb.max(y.abs())
    }
  }
  if sa == 0.0 || sb == 0.0 {
    return None
  }
  let mut aa = 0.0
  let mut ab = 0.0
  let mut bb = 0.0
  for i in 0..<nodes {
    for d in 0..<2 {
      let x = a[3 * i + d] / sa
      let y = b[3 * i + d] / sb
      aa += x * x
      ab += x * y
      bb += y * y
    }
  }
  Some((ab * ab / (aa * bb)).min(1.0))
}

///|
/// Adjacent levels compare frequency *rank*, with MAC reported separately.
/// A low MAC warns of mode crossings. Near a repeated eigenvalue the
/// individual eigenvectors can rotate even in a converged subspace.
pub fn convergence(
  model : @frame.Model,
  divisions : Array[Int32],
  count : Int32,
  nodal~ : Array[Double] = [],
) -> Array[MeshLevel] raise Error {
  guard divisions.length() >= 2 &&
    divisions.length() <= 10 &&
    count >= 1 &&
    count <= 64 else {
    raise ModeTracking("use 2..10 levels and 1..64 modes")
  }
  let levels = []
  let mut previous : Array[@dynamics.Mode] = []
  let mut last = 0
  for n in divisions {
    guard n > last else {
      raise ModeTracking("refinement levels must be increasing")
    }
    let refined = uniform(model, n)
    let system = @dynamics.prepare(refined.model, nodal=refined.masses(nodal))
    let modes = system.modes(count)
    let changes : Array[Double?] = []
    let agreement : Array[Double?] = []
    for i, m in modes {
      if i < previous.length() {
        let old = previous[i]
        changes.push(Some((old.frequency_hz / m.frequency_hz - 1.0).abs()))
        agreement.push(
          translation_mac(old.shape, m.shape, model.nodes.length()),
        )
      } else {
        changes.push(None)
        agreement.push(None)
      }
    }
    levels.push({
      divisions: n,
      nodes: refined.model.nodes.length(),
      elements: refined.model.members.length(),
      dofs: system.dimension(),
      frequencies: modes.map(m => m.frequency_hz),
      residuals: modes.map(m => m.residual),
      changes,
      shape_agreement: agreement,
    })
    previous = modes
    last = n
  }
  levels
}

///|
#derive(ToJson)
pub(all) struct Invariance {
  coarse : Array[Double]
  refined : Array[Double]
  difference : Array[Double]
  energy_before : Double
  energy_after : Double
  reaction_change : Double
}

///|
pub extend Invariance with ToJson::{to_json}

///|
/// Static prismatic Euler-Bernoulli fields with the exact member-load
/// particular solution are invariant under subdivision up to roundoff.
pub fn Refinement::compare(
  self : Refinement,
  load : @frame.Load,
  probes : Array[@study.Probe],
) -> Invariance raise Error {
  let fine_load = self.load(load)
  let fine_probes = []
  for p in probes {
    fine_probes.push(self.probe(p))
  }
  let coarse = @study.evaluate(self.source, load, probes)
  let refined = @study.evaluate(self.model, fine_load, fine_probes)
  let root = @frame.solve(self.source, load)
  let child = @frame.solve(self.model, fine_load)
  let work_a = @frame.work_balance(self.source, load, root)
  let work_b = @frame.work_balance(self.model, fine_load, child)
  let mut max_change = 0.0
  for i, r in root.reactions {
    max_change = max_change.max((r - child.reactions[i]).abs())
  }
  let difference = Array::makei(coarse.length(), i => refined[i] - coarse[i])
  {
    coarse,
    refined,
    difference,
    energy_before: work_a.strain_energy,
    energy_after: work_b.strain_energy,
    reaction_change: max_change,
  }
}
