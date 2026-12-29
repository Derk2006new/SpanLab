///|
/// Refine one variable at a time to distinguish mesh, truncation and
/// time sampling effects. Keep speed, mass distribution and damping fixed.
#derive(FromJson, ToJson)
pub(all) struct Level {
  divisions : Int32
  modes : Int32
  dt : Double
}

///|
pub extend Level with ToJson::{to_json}

///|
pub extend Level with @json.FromJson::{from_json}

///|
#derive(ToJson)
pub(all) struct Step {
  level : Level
  changed : String
  nodes : Int32
  frequencies_hz : Array[Double]
  samples : Int32
  indicators : Array[Indicator]
  difference : Array[Difference]
}

///|
pub extend Step with ToJson::{to_json}

///|
fn changing(a : Level, b : Level) -> String raise Error {
  if a.modes == b.modes && a.dt == b.dt && b.divisions > a.divisions {
    return "mesh"
  }
  if a.divisions == b.divisions && a.dt == b.dt && b.modes > a.modes {
    return "modes"
  }
  if a.divisions == b.divisions && a.modes == b.modes && b.dt < a.dt {
    return "sampling"
  }
  raise BadCrossing(
    "increase divisions, increase modes or decrease dt, one change per level",
  )
}

///|
pub fn convergence(
  model : @frame.Model,
  path : Array[@study.Leg],
  axles : Array[@study.Axle],
  dofs : Array[Int32],
  speed : Double,
  damping : Double,
  tail : Double,
  levels : Array[Level],
  nodal~ : Array[Double] = [],
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> Array[Step] raise Error {
  guard levels.length() >= 2 && levels.length() <= 12 else {
    raise BadCrossing("provide 2..12 successive refinement levels")
  }
  let changes = ["initial"]
  for i in 1..<levels.length() {
    changes.push(changing(levels[i - 1], levels[i]))
  }
  let out : Array[Step] = []
  let mut previous : Response? = None
  let mut cached : Bridge? = None
  let mut nodes = 0
  for i, level in levels {
    let bridge = match cached {
      Some(b) if changes[i] == "sampling" => b
      _ => {
        let mesh = @refine.uniform(model, level.divisions)
        let route = mesh.route(path)
        let mass = mesh.masses(nodal)
        nodes = mesh.model.nodes.length()
        prepare(
          mesh.model,
          route,
          axles,
          dofs,
          level.modes,
          nodal=mass,
          fx~,
          fy~,
        )
      }
    }
    guard bridge.modes.length() == level.modes else {
      raise BadCrossing("requested modes exceed available coordinates")
    }
    let response = bridge.run({ speed, damping, tail, dt: level.dt, })
    let difference = match previous {
      None => []
      Some(p) => p.compare(response)
    }
    out.push({
      level,
      changed: changes[i],
      nodes,
      frequencies_hz: response.frequencies_hz,
      samples: response.time.length(),
      indicators: response.indicators,
      difference,
    })
    previous = Some(response)
    cached = Some(bridge)
  }
  out
}
