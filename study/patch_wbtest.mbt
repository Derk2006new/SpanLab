///|
test "Finite contact patch peaks when centered, including inclined slope changes" {
  let probes = [
    response("moment", 4.0),
    response("shear", 4.0),
    response("v", 4.0),
  ]
  let line = influence(beam(), route(), probes)
  let b : Array[Block] = [{ offset: 0.0, extent: 2.0, intensity: 3.0, }]
  let r = line.sweep(b)
  close(r.tracks[0].maximum.value, 10.5)
  close(r.tracks[0].maximum.position, 5.0)
  close(r.tracks[2].minimum.position, 5.0)
  close(r.sample(5.0)[1], 0.0)
  close(r.tracks[1].closure, 0.0)
  close(r.sample(11.0)[2], 0.0)
}

///|
test "Overlapping blocks on reversed legs match independent static replay" {
  let probes = [
    response("moment", 3.375),
    response("shear", 3.375),
    response("v", 1.0),
  ]
  let b : Array[Block] = [
    { offset: 0.0, extent: 2.0, intensity: 3.0, },
    { offset: 1.5, extent: 8.5, intensity: 7.0, },
  ]
  let path = route(reverse=true)
  let model = beam()
  let r = influence(model, path, probes).sweep(b)
  let positions = r.events.copy()
  for t in r.tracks {
    positions.push(t.minimum.position)
    positions.push(t.maximum.position)
  }
  for i in 0..<51 {
    positions.push(i.to_double() * 0.347)
  }
  for x in positions {
    let expected = evaluate(model, block_load(model, path, b, x), probes)
    let actual = r.sample(x)
    for j, v in expected {
      close(actual[j], v)
    }
  }
}
