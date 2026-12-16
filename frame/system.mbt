///|
/// A factorized linear model. Each call to solve creates a separate load state.
/// stiffness and free are public inspection copies; changing their entries
/// cannot corrupt the factorization or alter future solutions.
pub struct System {
  stiffness : Array[Double]
  free : Array[Int32]
  priv elements : Array[Element]
  priv nodes : Array[Node]
  priv active : Array[Int32]
  priv fixed : Array[Bool]
  priv prescribed : Array[Double]
  priv settlement_load : Array[Double]
  priv springs : Array[Double]
  priv inactive : Array[Bool]
  priv factor : @algebra.Factor
}

///|
fn dof_name(dof : Int32) -> String {
  let label = match dof % 3 {
    0 => "ux"
    1 => "uy"
    _ => "rz"
  }
  "node " + (dof / 3).to_string() + " " + label
}

///|
/// Assemble once. The static condensation of end hinges is carried out at
/// element level, before the prescribed displacements are partitioned out.
pub fn prepare(model : Model) -> System raise Error {
  let count = model.nodes.length()
  let n = count * 3
  guard count >= 2 &&
    count <= 512 &&
    !model.members.is_empty() &&
    model.members.length() <= 4096 else {
    raise InvalidModel("expected 2..512 nodes and 1..4096 members")
  }
  for i, node in model.nodes {
    guard finite(node.x) && finite(node.y) else {
      raise InvalidModel("invalid coordinates at node " + i.to_string())
    }
  }
  let fixed = Array::make(n, false)
  let prescribed = Array::make(n, 0.0)
  for p in model.supports {
    guard p.dof >= 0 && p.dof < n && finite(p.value) else {
      raise InvalidModel("support DOF or prescribed value out of range")
    }
    guard !fixed[p.dof] else {
      raise InvalidModel("duplicate support at " + dof_name(p.dof))
    }
    fixed[p.dof] = true
    prescribed[p.dof] = p.value
  }
  let springs = Array::make(n, 0.0)
  for p in model.springs {
    guard p.dof >= 0 && p.dof < n && finite(p.k) && p.k > 0.0 else {
      raise InvalidModel("spring requires a valid DOF and positive stiffness")
    }
    springs[p.dof] += p.k
  }
  let stiffness = Array::make(n * n, 0.0)
  let elements : Array[Element] = []
  let incident = Array::make(count, false)
  let rotation = Array::make(count, false)
  for index, m in model.members {
    let el = element(model, index)
    el.assemble(stiffness, n)
    elements.push(el)
    incident[m.a] = true
    incident[m.b] = true
    if !m.truss {
      if !m.release_a {
        rotation[m.a] = true
      }
      if !m.release_b {
        rotation[m.b] = true
      }
    }
  }
  for i in 0..<count {
    guard incident[i] else {
      raise InvalidModel("isolated node " + i.to_string())
    }
  }
  let inactive = Array::make(n, false)
  let active : Array[Int32] = []
  for i in 0..<n {
    stiffness[n * i + i] += springs[i]
    if !fixed[i] {
      // Only a pin's unused rotation may be dropped. An unrestrained
      // translation is a physical mechanism, even for a lone truss.
      if i % 3 == 2 && !rotation[i / 3] && springs[i] == 0.0 {
        inactive[i] = true
      } else {
        active.push(i)
      }
    }
  }
  check_finite(stiffness, "assembled stiffness")
  let size = active.length()
  let reduced = Array::make(size * size, 0.0)
  let settlement_load = Array::make(size, 0.0)
  for i, row in active {
    for j, col in active {
      reduced[i * size + j] = stiffness[row * n + col]
    }
    for p in model.supports {
      settlement_load[i] -= stiffness[row * n + p.dof] * p.value
    }
  }
  check_finite(settlement_load, "prescribed displacement load")
  let factor = @algebra.factor(reduced, size) catch {
    @algebra.NotPositive(i) => {
      let where_ = if i >= 0 && i < size {
        dof_name(active[i])
      } else {
        "free subsystem"
      }
      raise Mechanism(
        "insufficient restraint or ill-conditioned stiffness near " + where_,
      )
    }
    other => raise other
  }
  {
    stiffness,
    free: active.copy(),
    elements,
    nodes: model.nodes.copy(),
    active,
    fixed,
    prescribed,
    settlement_load,
    springs,
    inactive,
    factor,
  }
}

///|
/// Minimum pivot of the diagonally scaled free stiffness matrix.
/// A diagnostic for relative loss of stiffness, not a condition number.
pub fn System::min_pivot(self : System) -> Double {
  self.factor.min_pivot
}

///|
/// Solve one case. Reuse prepare(model) for groups of cases sharing the
/// same elastic properties, releases, springs and imposed displacements.
pub fn solve(model : Model, load : Load) -> Solution raise Error {
  prepare(model).solve(load)
}
