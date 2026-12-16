///|
fn block_job(op : String, o : Map[String, Json]) -> Json raise Error {
  let model : @frame.Model = read(o, "model")
  let probes : Array[@study.Probe] = read(o, "probes")
  let path : Array[@study.Leg] = read(o, "path")
  let blocks : Array[@study.Block] = read(o, "blocks")
  let fx = optional(o, "fx", 0.0)
  let fy = optional(o, "fy", -1.0)
  let load = optional(o, "load", @frame.empty_load())
  if op == "sweep" {
    fields(o, ["model", "path", "blocks", "probes", "load", "fx", "fy"])
    let base = @study.evaluate(model, load, probes)
    let line = @study.influence(model, path, probes, fx~, fy~)
    return Json(line.sweep(blocks, baseline=base))
  }
  fields(o, [
    "model", "path", "blocks", "probes", "position", "load", "fx", "fy",
  ])
  let patch = @study.block_load(
    model,
    path,
    blocks,
    read(o, "position"),
    fx~,
    fy~,
  )
  load.lines.append(patch.lines)
  { "load": Json(load), "values": Json(@study.evaluate(model, load, probes)) }
}
