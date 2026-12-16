///|
fn main raise {
  let beam : @frame.Model = {
    nodes: [{ x: 0.0, y: 0.0, }, { x: 8.0, y: 0.0, }],
    members: [
      {
        a: 0,
        b: 1,
        area: 0.025,
        inertia: 0.0006,
        e: 2.0e11,
        density: 7850.0,
        truss: false,
        release_a: false,
        release_b: false,
      },
    ],
    supports: [
      { dof: 0, value: 0.0, },
      { dof: 1, value: 0.0, },
      { dof: 4, value: 0.0, },
    ],
    springs: [],
  }
  let path : Array[@study.Leg] = [{ bar: 0, reverse: false, }]
  let probes : Array[@study.Probe] = [
    { name: "midspan", kind: "moment", index: 0, x: 4.0, right: true, },
  ]
  let line = @study.influence(beam, path, probes)
  let axles = line.apply([{ offset: 0.0, weight: 6000.0, }])
  let blocks : Array[@study.Block] = [
    { offset: 0.0, extent: 2.0, intensity: 3000.0, },
  ]
  let rolling = line.sweep(blocks)
  let top = rolling.tracks[0].maximum
  let load = @study.block_load(beam, path, blocks, top.position)
  let check = @study.evaluate(beam, load, probes)
  println("Point contact (N m): \{axles.tracks[0].maximum.value}")
  println("2 m contact (N m): \{top.value}, leading edge (m): \{top.position}")
  println("Static replay (N m): \{check[0]}")
}
