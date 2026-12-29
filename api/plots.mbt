///|
#derive(FromJson, ToJson)
priv struct GroupForce {
  group : Int32
  fx : Double
  fy : Double
}

///|
fn mesh_job(o : Map[String, Json]) -> Json raise Error {
  fields(o, [
    "mesh", "length_scale", "properties", "restraints", "point_forces", "line_forces",
  ])
  let geometry = @exchange.read_msh(
    read(o, "mesh"),
    length_scale=optional(o, "length_scale", 1.0),
  )
  let model = geometry.model(read(o, "properties"), read(o, "restraints"))
  let points : Array[GroupForce] = optional(o, "point_forces", [])
  let lines : Array[GroupForce] = optional(o, "line_forces", [])
  let load = @frame.empty_load()
  for p in points {
    load.nodal.append(geometry.point_force(p.group, p.fx, p.fy))
  }
  for p in lines {
    load.lines.append(geometry.line_force(p.group, p.fx, p.fy))
  }
  let s = @frame.solve(model, load)
  {
    "solution": Json(s),
    "model": Json(model),
    "load": Json(load),
    "node_ids": Json(geometry.ids),
    "element_ids": Json(geometry.elements),
    "result_msh": Json(geometry.write_msh(result=s)),
  }
}

///|
fn diagram(o : Map[String, Json]) -> Json raise Error {
  fields(o, ["model", "load", "intervals", "bars"])
  let model : @frame.Model = read(o, "model")
  let load = optional(o, "load", @frame.empty_load())
  let intervals : Int32 = optional(o, "intervals", 32)
  let bars = optional(o, "bars", Array::makei(model.members.length(), i => i))
  guard !bars.is_empty() &&
    intervals > 0 &&
    intervals <= 512 &&
    bars.length() <= 65536 / (intervals + 1) else {
    raise Input("diagram grid exceeds limit")
  }
  let s = @frame.solve(model, load)
  let results : Array[Json] = []
  let seen : Map[Int32, Bool] = Map([])
  let mut emitted = 0
  for bar in bars {
    guard !seen.contains(bar) else {
      raise Input("duplicate member in diagram")
    }
    seen[bar] = true
    let len = @frame.length(model, bar)
    let x = Array::makei(intervals + 1, i => {
      if i == intervals {
        len
      } else {
        len * (i.to_double() / intervals.to_double())
      }
    })
    let values = @frame.sections(model, load, s, bar, x)
    let critical = @frame.critical_sections(model, load, s, bar)
    let motion = @frame.motion_sections(model, load, s, bar)
    emitted += values.length() + critical.length() + motion.length()
    guard emitted <= 131072 else { raise Input("too many section results") }
    results.push({
      "bar": Json(bar),
      "x": Json(x),
      "values": Json(values),
      "critical": Json(critical),
      "motion": Json(motion),
    })
  }
  {
    "solution": Json(s),
    "diagrams": Json::array(results),
    "energy": Json(@frame.work_balance(model, load, s)),
  }
}
