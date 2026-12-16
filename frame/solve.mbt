///|
/// Reconstruct internal hinge rotations before evaluating the elastic end
/// forces. A pin disconnects the member's rotation from the nodal rotation;
/// its own rotation follows from zero moment, including the applied loads.
fn Element::recover(
  self : Element,
  global : Array[Double],
  f : Array[Double],
) -> (Array[Double], Array[Double]) raise FrameError {
  let d = self.gather(global)
  let l = self.direction.span
  let axial = self.ea / l * (d[3] - d[0])
  let end_force = Array::make(6, 0.0)
  end_force[0] = -axial - f[0]
  end_force[3] = axial - f[3]
  let chord = (d[4] - d[1]) / l
  if self.bar.truss {
    d[2] = chord
    d[5] = chord
  } else {
    let h = self.ei / l
    let mut ra = d[2] - chord
    let mut rb = d[5] - chord
    let pin_a = self.bar.release_a
    let pin_b = self.bar.release_b
    if pin_a && pin_b {
      ra = (f[2] / 3.0 - f[5] / 6.0) / h
      rb = (f[5] / 3.0 - f[2] / 6.0) / h
    } else if pin_a {
      ra = f[2] / h / 4.0 - rb / 2.0
    } else if pin_b {
      rb = f[5] / h / 4.0 - ra / 2.0
    }
    if pin_a {
      d[2] = chord + ra
    }
    if pin_b {
      d[5] = chord + rb
    }
    let ma = if pin_a { f[2] } else { h * (4.0 * ra + 2.0 * rb) }
    let mb = if pin_b { f[5] } else { h * (2.0 * ra + 4.0 * rb) }
    let shear = (ma + mb) / l
    end_force[1] = shear - f[1]
    end_force[4] = -shear - f[4]
    end_force[2] = ma - f[2]
    end_force[5] = mb - f[5]
  }
  check_finite(d, "member displacement")
  check_finite(end_force, "member force")
  (d, end_force)
}

///|
/// Compute physical resultant force and moment about the coordinate origin
/// from the uncondensed external load vector and the ground reactions.
fn resultant(
  nodes : Array[Node],
  forces : Array[Double],
  reactions : Array[Double],
) -> Array[Double] raise FrameError {
  let mut x = 0.0
  let mut y = 0.0
  let mut moment = 0.0
  for i, node in nodes {
    let ix = 3 * i
    let fx = forces[ix] + reactions[ix]
    let fy = forces[ix + 1] + reactions[ix + 1]
    x += fx
    y += fy
    moment += forces[ix + 2] + reactions[ix + 2] + node.x * fy - node.y * fx
  }
  let result = [x, y, moment]
  check_finite(result, "external force balance")
  result
}

///|
/// Reuse the free stiffness factor. The reactions are recovered by a second
/// pass over physical member end actions, independent of the reduced solve.
pub fn System::solve(self : System, load : Load) -> Solution raise Error {
  let nodal = self.node_loads(load)
  let member_forces = self.member_loads(load)
  let effective = nodal.copy()
  let external = nodal.copy()
  for i, el in self.elements {
    let f = member_forces[i]
    el.scatter(el.condense(f), effective)
    el.scatter(f, external)
  }
  check_finite(effective, "assembled load")
  let rhs = Array::makei(self.active.length(), i => {
    effective[self.active[i]] + self.settlement_load[i]
  })
  let free_d = self.factor.solve(rhs)
  let d = self.prescribed.copy()
  for i, dof in self.active {
    d[dof] = free_d[i]
  }
  let ends : Array[Array[Double]] = []
  let local_displacements : Array[Array[Double]] = []
  let internal_actions = Array::make(d.length(), 0.0)
  for i, el in self.elements {
    let (motion, forces) = el.recover(d, member_forces[i])
    ends.push(forces)
    local_displacements.push(motion)
    el.scatter(forces, internal_actions)
  }
  let reactions = Array::make(d.length(), 0.0)
  let mut residual = 0.0
  for i in 0..<d.length() {
    let at_node = internal_actions[i] - nodal[i]
    if self.fixed[i] {
      // Includes the spring at a prescribed DOF. The combined ground
      // reaction therefore does not double count any spring contribution.
      reactions[i] = at_node
    } else {
      reactions[i] = -self.springs[i] * d[i]
      let defect = (at_node - reactions[i]).abs()
      guard finite(defect) else {
        raise Numerical("non-finite equilibrium defect")
      }
      residual = residual.max(defect)
    }
  }
  check_finite(reactions, "support reaction")
  let balance = resultant(self.nodes, external, reactions)
  { displacements: d, reactions, ends, local_displacements, residual, balance, }
}
