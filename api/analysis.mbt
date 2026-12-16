///|
fn section_job(op : String, o : Map[String, Json]) -> Json raise Error {
  let shape : @section.Shape = read(o, "shape")
  let p = shape.properties()
  if op == "section" {
    fields(o, ["shape"])
    return Json(p)
  }
  fields(o, ["shape", "model", "load", "bar"])
  let model : @frame.Model = read(o, "model")
  let bar : Int32 = read(o, "bar")
  guard bar >= 0 && bar < model.members.length() else {
    raise Input("member index outside model")
  }
  let members = model.members.copy()
  members[bar] = p.apply_to(members[bar])
  let updated : @frame.Model = { ..model, members, }
  let load = optional(o, "load", @frame.empty_load())
  let s = @frame.solve(updated, load)
  {
    "properties": Json(p),
    "solution": Json(s),
    "model": Json(updated),
    "range": Json(p.stress_range(updated, load, s, bar)),
  }
}

///|
fn refine_job(op : String, o : Map[String, Json]) -> Json raise Error {
  let model : @frame.Model = read(o, "model")
  let divisions : Array[Int32] = read(o, "divisions")
  if op == "convergence" {
    fields(o, ["model", "divisions", "count", "nodal_mass"])
    return Json(
      @refine.convergence(
        model,
        divisions,
        read(o, "count"),
        nodal=optional(o, "nodal_mass", []),
      ),
    )
  }
  fields(o, ["model", "divisions", "load", "probes", "nodal_mass", "path"])
  let mesh = @refine.split(model, divisions)
  let load = optional(o, "load", @frame.empty_load())
  let probes : Array[@study.Probe] = optional(o, "probes", [])
  let report : Json = if probes.is_empty() {
    Json::null()
  } else {
    Json(mesh.compare(load, probes))
  }
  let mapped = []
  for p in probes {
    mapped.push(mesh.probe(p))
  }
  {
    "model": Json(mesh.model),
    "children": Json(mesh.children),
    "load": Json(mesh.load(load)),
    "nodal_mass": Json(mesh.masses(optional(o, "nodal_mass", []))),
    "path": Json(mesh.route(optional(o, "path", []))),
    "probes": Json(mapped),
    "comparison": report,
  }
}

///|
fn inference_job(o : Map[String, Json]) -> Json raise Error {
  fields(o, ["model", "cases", "probes", "readings", "targets", "load"])
  Json(
    @identify.infer(
      read(o, "model"),
      read(o, "cases"),
      read(o, "probes"),
      read(o, "readings"),
      optional(o, "targets", []),
      known=optional(o, "load", @frame.empty_load()),
    ),
  )
}

///|
/// Replay an exact axle configuration so users can inspect every section,
/// not just the few probes for which the passage was computed.
fn vehicle_job(o : Map[String, Json]) -> Json raise Error {
  fields(o, ["model", "path", "axles", "position", "probes", "load", "fx", "fy"])
  let model : @frame.Model = read(o, "model")
  let probes : Array[@study.Probe] = read(o, "probes")
  let wheels = @study.vehicle_load(
    model,
    read(o, "path"),
    read(o, "axles"),
    read(o, "position"),
    cuts=probes,
    fx=optional(o, "fx", 0.0),
    fy=optional(o, "fy", -1.0),
  )
  let load = optional(o, "load", @frame.empty_load())
  load.points.append(wheels.points)
  load.nodal.append(wheels.nodal)
  { "load": Json(load), "values": Json(@study.evaluate(model, load, probes)) }
}
