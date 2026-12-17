///|
fn crossing_job(op : String, o : Map[String, Json]) -> Json raise Error {
  fields(o, [
    "model", "path", "axles", "dofs", "count", "input", "nodal_mass", "fx", "fy",
  ])
  let bridge = @crossing.prepare(
    read(o, "model"),
    read(o, "path"),
    read(o, "axles"),
    read(o, "dofs"),
    read(o, "count"),
    nodal=optional(o, "nodal_mass", []),
    fx=optional(o, "fx", 0.0),
    fy=optional(o, "fy", -1.0),
  )
  match op {
    "speeds" => Json(bridge.scan(read(o, "input")))
    "peak_check" => Json(bridge.check_peaks(read(o, "input")))
    _ => Json(bridge.run(read(o, "input")))
  }
}
