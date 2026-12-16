///|
fn specimen() -> String {
  "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n0 2 \"Fixed base\"\n1 8 \"Incline\"\n$EndPhysicalNames\n$Nodes\n2\n75 0 0 0\n12 3000 4000 0\n$EndNodes\n$Elements\n3\n62 15 2 2 33 75\n94 15 2 6 44 12\n37 1 2 8 10 75 12\n$EndElements\n"
}

///|
test "Sparse tags, physical groups, global to local loads, and view-bearing mesh" {
  let mesh = read_msh(specimen(), length_scale=0.001)
  assert_true(mesh.ids == [75, 12] && mesh.elements == [37])
  assert_true(mesh.point_names.get(2) == Some("Fixed base"))
  let model = mesh.model(
    [
      {
        group: 8,
        e: 2.0e11,
        area: 0.01,
        inertia: 0.0001,
        density: 7800.0,
        truss: false,
      },
    ],
    [{ group: 2, dx: true, dy: true, rz: true, }],
  )
  let load : @frame.Load = {
    nodal: mesh.point_force(6, 0.0, -100.0),
    points: [],
    lines: mesh.line_force(8, 0.0, -10.0),
    strains: [],
  }
  let sol = @frame.solve(model, load)
  assert_true((sol.reactions[1] - 150.0).abs() < 1.0e-7)
  assert_true((sol.reactions[2] - 375.0).abs() < 1.0e-7)
  let text = mesh.write_msh(result=sol)
  assert_true((Some(read_msh(text)) catch { _ => None }) is None)
  let copy = read_msh(text, discard_results=true)
  assert_true(copy.groups == mesh.groups && copy.bars == mesh.bars)
  assert_true(copy.nodes[1].x == 3.0 && copy.nodes[1].y == 4.0)
}

///|
test "Reject missing assignments, wrong version and dangling element" {
  let mesh = read_msh(specimen())
  assert_true((Some(mesh.model([], [])) catch { _ => None }) is None)
  for
    bad in [
      specimen().replace(old="2.2 0", new="4.1 0"),
      specimen().replace(old="10 75 12", new="10 75 91"),
      specimen().replace(old="4000 0", new="4000 1"),
    ] {
    assert_true((Some(read_msh(bad)) catch { _ => None }) is None)
  }
}
