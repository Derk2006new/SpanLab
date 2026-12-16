///|
/// The linear axial and cubic Hermite transverse basis are integrated
/// independently. A bar interpolates *both* translations linearly even if
/// a transverse velocity produces no first-order axial strain.
fn member_mass(length : Double, mass : Double, truss : Bool) -> Array[Double] {
  let out = Array::make(36, 0.0)
  out[0] = mass / 3.0
  out[3] = mass / 6.0
  out[18] = out[3]
  out[21] = out[0]
  if truss {
    out[7] = out[0]
    out[10] = out[3]
    out[25] = out[3]
    out[28] = out[0]
    return out
  }
  // Integral of N_i N_j on [0,1], in block order v_a, rz_a, v_b, rz_b.
  let l = length
  let ll = l * l
  let hermite = [
    156.0,
    22.0 * l,
    54.0,
    -13.0 * l,
    22.0 * l,
    4.0 * ll,
    13.0 * l,
    -3.0 * ll,
    54.0,
    13.0 * l,
    156.0,
    -22.0 * l,
    -13.0 * l,
    -3.0 * ll,
    -22.0 * l,
    4.0 * ll,
  ]
  let order = [1, 2, 4, 5]
  for i in 0..<4 {
    for j in 0..<4 {
      out[order[i] * 6 + order[j]] = mass * (hermite[i * 4 + j] / 420.0)
    }
  }
  out
}

///|
/// Assemble T^T A T for one beam. A released rotational DOF can point
/// to a private beam coordinate beyond the public 3*node_count range.
fn scatter(
  target : Array[Double],
  size : Int32,
  ids : Array[Int32],
  transform : Array[Double],
  block : Array[Double],
  sign : Double,
) -> Unit {
  let product = Array::make(36, 0.0)
  for i in 0..<6 {
    for k in 0..<6 {
      let x = block[i * 6 + k]
      if x != 0.0 {
        for j in 0..<6 {
          product[i * 6 + j] += x * transform[k * 6 + j]
        }
      }
    }
  }
  for i in 0..<6 {
    for j in i..<6 {
      let mut sum = 0.0
      for k in 0..<6 {
        sum += transform[k * 6 + i] * product[k * 6 + j]
      }
      let a = ids[i]
      let b = ids[j]
      target[a * size + b] += sign * sum
      if a != b {
        target[b * size + a] += sign * sum
      }
    }
  }
}

///|
fn end_indices(beam : @frame.Member) -> Array[Int32] {
  let a = 3 * beam.a
  let b = 3 * beam.b
  [a, a + 1, a + 2, b, b + 1, b + 2]
}

///|
fn massive_hinges(model : @frame.Model) -> Array[Int32] {
  let ends = []
  for i, beam in model.members {
    if beam.density > 0.0 && !beam.truss {
      if beam.release_a {
        ends.push(2 * i)
      }
      if beam.release_b {
        ends.push(2 * i + 1)
      }
    }
  }
  ends
}

///|
/// Exactly eliminate the rows with zero mass. With proportional damping,
/// the same kinematic constraints hold for signals starting from rest
/// provided these algebraic coordinates have no applied force.
fn reduce_system(
  physical : Int32,
  free : Array[Int32],
  hinges : Array[Int32],
  mass : Array[Double],
  stiffness : Array[Double],
  mx : Double,
  my : Double,
) -> System raise {
  let size = physical + hinges.length()
  let active = []
  let passive = []
  for i in free {
    if mass[i * size + i] == 0.0 {
      for j in 0..<size {
        guard mass[i * size + j] == 0.0 else {
          raise InvalidMass(
            "zero mass diagonal with a nonzero inertial coupling",
          )
        }
      }
      passive.push(i)
    } else {
      active.push(i)
    }
  }
  let n = active.length()
  let p = passive.length()
  guard n > 0 else {
    raise InvalidMass("at least one free DOF must carry positive inertia")
  }
  guard n <= 384 && p <= 384 else {
    raise DynamicLimit("maximum 384 inertial and 384 massless coordinates")
  }
  let lifting = Array::make(size * n, 0.0)
  for j, i in active {
    lifting[i * n + j] = 1.0
  }
  if p > 0 {
    let kzz = Array::makei(p * p, idx => {
      stiffness[passive[idx / p] * size + passive[idx % p]]
    })
    let solver = @algebra.factor(kzz, p)
    for j, d in active {
      let rhs = Array::makei(p, i => -stiffness[passive[i] * size + d])
      let recovery = solver.solve(rhs)
      for i, h in passive {
        lifting[h * n + j] = recovery[i]
      }
    }
  }
  let k = Array::make(n * n, 0.0)
  let m = Array::make(n * n, 0.0)
  let bx = Array::make(n, 0.0)
  let by = Array::make(n, 0.0)
  for i, r in active {
    // Full rigid translation includes constrained coordinates: a basis
    // function can overlap a fixed-end function in a consistent mass.
    for node in 0..<(physical / 3) {
      bx[i] += mass[r * size + 3 * node]
      by[i] += mass[r * size + 3 * node + 1]
    }
    for j in i..<n {
      let c = active[j]
      let mut v = stiffness[r * size + c]
      for h in passive {
        v += stiffness[r * size + h] * lifting[h * n + j]
      }
      k[i * n + j] = v
      k[j * n + i] = v
      m[i * n + j] = mass[r * size + c]
      m[j * n + i] = m[i * n + j]
    }
  }
  check_numeric(lifting)
  check_numeric(bx)
  check_numeric(by)
  // Force an early diagnostic before any positive-frequency solve.
  ignore(@algebra.factor(m, n))
  ignore(@algebra.factor(k, n))
  { physical, active, lifting, free, hinges, m, k, bx, by, mx, my, }
}

///|
/// Prepare small-displacement vibration about the unloaded reference or
/// a static equilibrium. Prescribed supports have zero dynamic increments.
/// nodal is either empty or a full [mx,my,Jz] array in node order.
pub fn prepare(
  model : @frame.Model,
  nodal~ : Array[Double] = [],
) -> System raise {
  let stat = @frame.prepare(model)
  let physical = 3 * model.nodes.length()
  let hinges = massive_hinges(model)
  let size = physical + hinges.length()
  guard size <= 1152 && stat.free.length() + hinges.length() <= 768 else {
    raise DynamicLimit("too many node and beam-end coordinates")
  }
  guard nodal.is_empty() || nodal.length() == physical else {
    raise InvalidMass("nodal masses must contain mx, my and Jz for every node")
  }
  let free = stat.free.copy()
  let k = Array::make(size * size, 0.0)
  let m = Array::make(size * size, 0.0)
  let mut mx = 0.0
  let mut my = 0.0
  for i in 0..<physical {
    for j in 0..<physical {
      k[i * size + j] = stat.stiffness[i * physical + j]
    }
  }
  for i, v in nodal {
    guard finite(v) && v >= 0.0 else {
      raise InvalidMass(
        "nodal mass and rotary inertia must be finite and nonnegative",
      )
    }
    if v > 0.0 && !free.contains(i) && !model.supports.any(s => s.dof == i) {
      raise InvalidMass("inertia attached to a disconnected, unrestrained DOF")
    }
    m[i * size + i] = v
    if i % 3 == 0 {
      mx += v
    } else if i % 3 == 1 {
      my += v
    }
  }
  let mut h = physical
  for index, beam in model.members {
    if beam.density == 0.0 {
      continue
    }
    let length = @frame.length(model, index)
    let weight = beam.density * beam.area * length
    guard finite(weight) && weight > 0.0 else {
      raise InvalidMass("beam mass must be positive and representable")
    }
    mx += weight
    my += weight
    let ids = end_indices(beam)
    let turn = @frame.transformation(model, index)
    if !beam.truss && (beam.release_a || beam.release_b) {
      // Restore the uncondensed beam using internal rotations. Applying
      // static end condensation to M alone would lose rotary dynamics.
      let reduced = @frame.local_stiffness(model, index)
      scatter(k, size, ids, turn, reduced, -1.0)
      if beam.release_a {
        ids[2] = h
        free.push(h)
        h += 1
      }
      if beam.release_b {
        ids[5] = h
        free.push(h)
        h += 1
      }
      let full = @frame.local_stiffness(model, index, condensed=false)
      scatter(k, size, ids, turn, full, 1.0)
    }
    let block = member_mass(length, weight, beam.truss)
    guard block[0] > 0.0 && (beam.truss || (block[7] > 0.0 && block[14] > 0.0)) else {
      raise InvalidMass("consistent mass underflow")
    }
    scatter(m, size, ids, turn, block, 1.0)
  }
  check_numeric(m)
  check_numeric(k)
  check_numeric([mx, my])
  reduce_system(physical, free, hinges, m, k, mx, my)
}
