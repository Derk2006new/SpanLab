///|
/// Per-member energies are indexed by bar. Work terms use final force
/// dotted with final displacement, with no ramp factor. For a linear
/// solution W_ext - W_initial = 2 * strain_energy, including springs.
#derive(ToJson)
pub(all) struct WorkBalance {
  axial_energy : Array[Double]
  bending_energy : Array[Double]
  spring_energy : Double
  strain_energy : Double
  nodal_work : Double
  point_work : Double
  line_work : Double
  support_work : Double
  initial_strain_work : Double
  defect : Double
  relative_defect : Double
}

///|
pub extend WorkBalance with ToJson::{to_json}

///|
/// Neumaier accumulation is relevant to problems where opposing loads
/// do nearly equal and opposite work, or stiff and flexible members coexist.
priv struct Sum {
  mut main : Double
  mut extra : Double
}

///|
fn Sum::new() -> Sum {
  { main: 0.0, extra: 0.0, }
}

///|
fn Sum::add(self : Sum, x : Double) -> Unit {
  let next = self.main + x
  if self.main.abs() >= x.abs() {
    self.extra += self.main - next + x
  } else {
    self.extra += x - next + self.main
  }
  self.main = next
}

///|
fn Sum::value(self : Sum) -> Double raise FrameError {
  let v = self.main + self.extra
  guard finite(v) else { raise Numerical("work or energy overflow") }
  v
}

///|
/// Once the domain has been split at load discontinuities, N is quadratic,
/// M cubic, and v quintic at most. Four-point Gauss-Legendre integrates
/// all of N², M² and q·d exactly, up to floating point rounding.
fn Field::energy(
  self : Field,
  line_work : Sum,
  point_work : Sum,
  strain_work : Sum,
) -> (Double, Double) raise FrameError {
  let axial = Sum::new()
  let bending = Sum::new()
  for p in self.points {
    let cut = self.at(p.x, true)
    point_work.add(p.px * cut.u + p.py * cut.v)
  }
  let bounds = self.breaks()
  let positions = [
    0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970262,
  ]
  let weights = [
    0.17392742256872693, 0.32607257743127307, 0.32607257743127307, 0.17392742256872693,
  ]
  for i in 1..<bounds.length() {
    let a = bounds[i - 1]
    let b = bounds[i]
    let (x0, x1, y0, y1) = self.intensities(a, b)
    for j, t in positions {
      let x = a + (b - a) * t
      let w = (b - a) * weights[j]
      let qx = x0 * (1.0 - t) + x1 * t
      let qy = y0 * (1.0 - t) + y1 * t
      let s = self.at(x, x != b)
      let n = s.axial
      axial.add(0.5 * w * (n / self.el.ea) * n)
      if !self.el.bar.truss {
        let m = s.moment
        bending.add(0.5 * w * (m / self.el.ei) * m)
      }
      line_work.add(w * (qx * s.u + qy * s.v))
      strain_work.add(w * n * self.strain)
    }
  }
  (axial.value(), bending.value())
}

///|
/// Calculate energies from the recovered *interior* force fields. Evaluating
/// 1/2 dᵀKd on the assembled nodes would omit load-induced displacement
/// between nodes, including all flexure of a simply supported one-span beam
/// modeled with two released ends.
pub fn work_balance(
  model : Model,
  load : Load,
  solved : Solution,
) -> WorkBalance raise Error {
  let n = model.nodes.length() * 3
  let count = model.members.length()
  let d = solved.displacements
  guard n >= 6 &&
    n <= 1536 &&
    count > 0 &&
    count <= 4096 &&
    d.length() == n &&
    solved.reactions.length() == n else {
    raise InvalidStation("solution dimensions do not match the requested model")
  }
  let spring = Sum::new()
  let nodal = Sum::new()
  let point = Sum::new()
  let line = Sum::new()
  let support = Sum::new()
  let initial = Sum::new()
  let stored = Sum::new()
  let stiffness = Array::make(n, 0.0)
  let restraint = Array::make(n, false)
  for s in model.springs {
    guard s.dof >= 0 && s.dof < n && s.k > 0.0 && finite(s.k) else {
      raise InvalidModel("invalid spring for work calculation")
    }
    stiffness[s.dof] += s.k
    spring.add(0.5 * s.k * d[s.dof] * d[s.dof])
  }
  for p in model.supports {
    guard p.dof >= 0 && p.dof < n && !restraint[p.dof] && p.value == d[p.dof] else {
      raise InvalidModel("prescribed displacement inconsistent with solution")
    }
    restraint[p.dof] = true
    // A spring on an imposed displacement shares the same ground reaction.
    // Extract the load required to impose the specified displacement.
    let force = solved.reactions[p.dof] + stiffness[p.dof] * p.value
    support.add(force * p.value)
  }
  for p in load.nodal {
    guard p.dof >= 0 && p.dof < n && finite(p.value) else {
      raise InvalidLoad("invalid nodal force for work calculation")
    }
    nodal.add(p.value * d[p.dof])
  }
  // Bucket the load case before integrating. Empty bars need no search
  // through the point and distributed loads of the other members.
  let by_bar = Array::makei(count, _ => empty_load())
  for p in load.points {
    guard p.bar >= 0 && p.bar < count else {
      raise InvalidLoad("point force references an unknown member")
    }
    by_bar[p.bar].points.push(p)
  }
  for q in load.lines {
    guard q.bar >= 0 && q.bar < count else {
      raise InvalidLoad("line load references an unknown member")
    }
    by_bar[q.bar].lines.push(q)
  }
  for e in load.strains {
    guard e.bar >= 0 && e.bar < count else {
      raise InvalidLoad("initial strain references an unknown member")
    }
    by_bar[e.bar].strains.push(e)
  }
  let axial_energy = []
  let bending_energy = []
  for i, loads in by_bar {
    let row = field(model, loads, solved, i)
    let (axial, bending) = row.energy(line, point, initial)
    axial_energy.push(axial)
    bending_energy.push(bending)
    stored.add(axial)
    stored.add(bending)
  }
  let spring_energy = spring.value()
  stored.add(spring_energy)
  let strain_energy = stored.value()
  let nodal_work = nodal.value()
  let point_work = point.value()
  let line_work = line.value()
  let support_work = support.value()
  let initial_strain_work = initial.value()
  let residual = Sum::new()
  let scale = Sum::new()
  for
    term in [
      nodal_work,
      point_work,
      line_work,
      support_work,
      -initial_strain_work,
      -2.0 * strain_energy,
    ] {
    residual.add(term)
    scale.add(term.abs())
  }
  let defect = residual.value()
  let size = scale.value()
  let relative_defect = if size > 0.0 { defect.abs() / size } else { 0.0 }
  {
    axial_energy,
    bending_energy,
    spring_energy,
    strain_energy,
    nodal_work,
    point_work,
    line_work,
    support_work,
    initial_strain_work,
    defect,
    relative_defect,
  }
}
