///|
fn check_probes(
  model : @frame.Model,
  probes : Array[Probe],
) -> Unit raise Error {
  guard !probes.is_empty() && probes.length() <= 2048 else {
    raise StudyLimit("a study needs 1..2048 probes")
  }
  let names : Map[String, Int32] = Map([])
  for i, p in probes {
    unique_name(names, p.name, i)
    match p.kind {
      "displacement" | "reaction" => {
        guard p.index >= 0 && p.index < 3 * model.nodes.length() && p.x == 0.0 else {
          raise InvalidStudy("node probe needs a valid DOF and x=0: " + p.name)
        }
      }
      "axial" | "shear" | "moment" | "u" | "v" | "rotation" => {
        guard p.index >= 0 && p.index < model.members.length() else {
          raise InvalidStudy("member probe out of range: " + p.name)
        }
        let l = @frame.length(model, p.index)
        guard finite(p.x) && p.x >= 0.0 && p.x <= l else {
          raise InvalidStudy("section outside member: " + p.name)
        }
      }
      _ => raise InvalidStudy("unknown probe kind: " + p.kind)
    }
  }
}

///|
fn observe(
  model : @frame.Model,
  load : @frame.Load,
  solution : @frame.Solution,
  probes : Array[Probe],
) -> Array[Double] raise Error {
  let row = []
  for p in probes {
    let value = match p.kind {
      "displacement" => solution.displacements[p.index]
      "reaction" => solution.reactions[p.index]
      _ => {
        let s = @frame.section(
          model,
          load,
          solution,
          p.index,
          p.x,
          right=p.right,
        )
        match p.kind {
          "axial" => s.axial
          "shear" => s.shear
          "moment" => s.moment
          "u" => s.u
          "v" => s.v
          "rotation" => s.rotation
          _ => raise InvalidStudy("unknown section response: " + p.kind)
        }
      }
    }
    row.push(checked(value))
  }
  row
}

///|
/// Solve once and return scalar observations in the requested order.
pub fn evaluate(
  model : @frame.Model,
  load : @frame.Load,
  probes : Array[Probe],
) -> Array[Double] raise Error {
  check_probes(model, probes)
  observe(model, load, @frame.solve(model, load), probes)
}

///|
fn case_index(cases : Array[Case]) -> Map[String, Int32] raise StudyError {
  guard !cases.is_empty() && cases.length() <= 1024 else {
    raise StudyLimit("a study needs 1..1024 load cases")
  }
  let lookup : Map[String, Int32] = Map([])
  for i, item in cases {
    unique_name(lookup, item.name, i)
  }
  lookup
}

///|
fn expand(
  cases : Array[Case],
  lookup : Map[String, Int32],
  factors : Array[Factor],
) -> @frame.Load raise StudyError {
  guard !factors.is_empty() && factors.length() <= cases.length() else {
    raise InvalidStudy("a combination must mention one or more distinct cases")
  }
  let used : Map[String, Int32] = Map([])
  let load = @frame.empty_load()
  let mut total = 0L
  for i, factor in factors {
    unique_name(used, factor.source, i)
    guard lookup.get(factor.source) is Some(idx) else {
      raise InvalidStudy("unknown load case: " + factor.source)
    }
    let scale = factor.scale
    guard finite(scale) else { raise InvalidStudy("nonfinite load factor") }
    let x = cases[idx].load
    total += x.nodal.length().to_int64() +
      x.points.length().to_int64() +
      x.lines.length().to_int64() +
      x.strains.length().to_int64()
    guard total <= 65536L else {
      raise StudyLimit("combined load exceeds 65536 entries")
    }
    for n in x.nodal {
      load.nodal.push({ dof: n.dof, value: checked(n.value * scale), })
    }
    for p in x.points {
      load.points.push({
        bar: p.bar,
        x: p.x,
        px: checked(p.px * scale),
        py: checked(p.py * scale),
      })
    }
    for q in x.lines {
      load.lines.push({
        bar: q.bar,
        x0: q.x0,
        x1: q.x1,
        qx0: checked(q.qx0 * scale),
        qx1: checked(q.qx1 * scale),
        qy0: checked(q.qy0 * scale),
        qy1: checked(q.qy1 * scale),
      })
    }
    for s in x.strains {
      load.strains.push({ bar: s.bar, value: checked(s.value * scale), })
    }
  }
  load
}

///|
/// Scale forces, moments, distributed-load ordinates and free strains.
/// Coordinates and the model's prescribed displacements are never scaled.
pub fn combine(
  cases : Array[Case],
  factors : Array[Factor],
) -> @frame.Load raise Error {
  expand(cases, case_index(cases), factors)
}

///|
/// If combinations is empty, keep one result per original case. Otherwise
/// assemble each requested physical load before solving, so that a support
/// settlement contributes once even if the coefficients do not sum to one.
pub fn envelope(
  model : @frame.Model,
  cases : Array[Case],
  combinations : Array[Combination],
  probes : Array[Probe],
) -> Envelope raise Error {
  let lookup = case_index(cases)
  check_probes(model, probes)
  let raw = combinations.is_empty()
  let rows = if raw { cases.length() } else { combinations.length() }
  guard rows <= 4096 && rows.to_int64() * probes.length().to_int64() <= 1048576L else {
    raise StudyLimit("too many combination rows or observations")
  }
  let system = @frame.prepare(model)
  let values : Array[Array[Double]] = []
  let names = []
  let seen : Map[String, Int32] = Map([])
  let minima : Array[Control] = []
  let maxima : Array[Control] = []
  for i in 0..<rows {
    let name = if raw { cases[i].name } else { combinations[i].name }
    unique_name(seen, name, i)
    let load = if raw {
      cases[i].load
    } else {
      expand(cases, lookup, combinations[i].factors)
    }
    let row = observe(model, load, system.solve(load), probes)
    names.push(name)
    values.push(row)
    for j, value in row {
      let control : Control = { name, index: i, value, }
      if i == 0 {
        minima.push(control)
        maxima.push(control)
      } else {
        if value < minima[j].value {
          minima[j] = control
        }
        if value > maxima[j].value {
          maxima[j] = control
        }
      }
    }
  }
  { names, probes: probes.copy(), values, minima, maxima, }
}

///|
/// Recover the simultaneous response that produced the extreme at one
/// probe. This protects downstream checks from inadvertently combining
/// maxima from independent physical load cases.
pub fn Envelope::governing(
  self : Envelope,
  column : Int32,
  maximum~ : Bool = true,
) -> Array[Double] raise Error {
  let extremes = if maximum { self.maxima } else { self.minima }
  guard column >= 0 && column < extremes.length() else {
    raise InvalidStudy("governing column out of range")
  }
  let index = extremes[column].index
  guard index >= 0 &&
    index < self.values.length() &&
    self.values[index].length() == self.probes.length() else {
    raise InvalidStudy("inconsistent envelope row")
  }
  self.values[index].copy()
}
