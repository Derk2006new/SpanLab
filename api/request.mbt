///|
priv suberror InputError {
  Input(String)
}

///|
fn fields(obj : Map[String, Json], names : Array[String]) -> Unit raise Error {
  for key in obj.keys() {
    guard key == "operation" || names.contains(key) else {
      raise Input("unknown option: " + key)
    }
  }
}

///|
/// Typed decoders can accept extra keys and truncate a numeric index.
/// Compare the parsed representation with its public, typed representation
/// before executing anything that could silently select a different node.
fn exact(raw : Json, normalized : Json, path : String) -> Unit raise Error {
  match (raw, normalized) {
    (Object(src), Object(dst)) =>
      for key, v in src {
        guard dst.get(key) is Some(w) else {
          raise Input(path + ": unexpected field " + key)
        }
        exact(v, w, path + "." + key)
      }
    (Array(src), Array(dst)) => {
      guard src.length() == dst.length() else {
        raise Input("unexpected length at " + path)
      }
      for i in 0..<src.length() {
        exact(src[i], dst[i], path + "[\{i}]")
      }
    }
    (Number(a, ..), Number(b, ..)) => {
      guard a == b && !a.is_inf() && !a.is_nan() else {
        raise Input("invalid number or fractional index at " + path)
      }
    }
    _ => {
      guard raw == normalized else {
        raise Input("unexpected value at " + path)
      }
    }
  }
}

///|
fn[T : @json.FromJson + ToJson] read(
  o : Map[String, Json],
  k : String,
) -> T raise Error {
  guard o.get(k) is Some(raw) else { raise Input("missing " + k) }
  let value : T = @json.from_json(raw) catch {
    e => raise Input(k + ": " + e.to_string())
  }
  exact(raw, ToJson::to_json(value), k)
  value
}

///|
fn[T : @json.FromJson + ToJson] optional(
  o : Map[String, Json],
  k : String,
  default_value : T,
) -> T raise Error {
  if o.contains(k) {
    read(o, k)
  } else {
    default_value
  }
}

///|
fn dynamics_job(op : String, o : Map[String, Json]) -> Json raise Error {
  if op == "modes" {
    fields(o, ["model", "count", "nodal_mass"])
  } else {
    fields(o, ["model", "input", "nodal_mass"])
  }
  let model : @frame.Model = read(o, "model")
  let system = @dynamics.prepare(model, nodal=optional(o, "nodal_mass", []))
  match op {
    "modes" => {
      let (mx, my) = system.total_mass()
      {
        "modes": Json(system.modes(optional(o, "count", 6))),
        "mass_x": Json(mx),
        "mass_y": Json(my),
        "dimension": Json(system.dimension()),
        "condensed_dofs": Json(system.condensed_dofs()),
        "hinge_ends": Json(system.hinge_ends()),
      }
    }
    "harmonic" => Json(system.harmonic(read(o, "input")))
    _ => Json(system.history(read(o, "input")))
  }
}

///|
fn execute(o : Map[String, Json]) -> Json raise Error {
  let op : String = read(o, "operation")
  match op {
    "modes" | "harmonic" | "history" => dynamics_job(op, o)
    "spectrum" => {
      fields(o, ["input"])
      Json(@dynamics.spectrum(read(o, "input")))
    }
    "mesh" => mesh_job(o)
    "section" | "stress" => section_job(op, o)
    "refine" | "convergence" => refine_job(op, o)
    "identify" => inference_job(o)
    "vehicle" => vehicle_job(o)
    "crossing_convergence" => {
      fields(o, [
        "model", "path", "axles", "dofs", "speed", "damping", "tail", "levels", "nodal_mass",
        "fx", "fy",
      ])
      Json(
        @crossing.convergence(
          read(o, "model"),
          read(o, "path"),
          read(o, "axles"),
          read(o, "dofs"),
          read(o, "speed"),
          read(o, "damping"),
          read(o, "tail"),
          read(o, "levels"),
          nodal=optional(o, "nodal_mass", []),
          fx=optional(o, "fx", 0.0),
          fy=optional(o, "fy", -1.0),
        ),
      )
    }
    "crossing" | "speeds" | "peak_check" => crossing_job(op, o)
    "sweep" | "block" => block_job(op, o)
    "diagram" => diagram(o)
    "envelope" => {
      fields(o, ["model", "cases", "combinations", "probes"])
      Json(
        @study.envelope(
          read(o, "model"),
          read(o, "cases"),
          optional(o, "combinations", []),
          read(o, "probes"),
        ),
      )
    }
    "moving" => {
      fields(o, ["model", "load", "path", "axles", "probes", "fx", "fy"])
      Json(
        @study.moving(
          read(o, "model"),
          optional(o, "load", @frame.empty_load()),
          read(o, "path"),
          read(o, "axles"),
          read(o, "probes"),
          fx=optional(o, "fx", 0.0),
          fy=optional(o, "fy", -1.0),
        ),
      )
    }
    "static" => {
      fields(o, ["model", "load"])
      let model : @frame.Model = read(o, "model")
      let load = optional(o, "load", @frame.empty_load())
      Json(@frame.solve(model, load))
    }
    _ => raise Input("unknown operation: " + op)
  }
}

///|
fn describe(e : Error) -> String {
  match e {
    Input(s)
    | @crossing.BadCrossing(s)
    | @crossing.Resolution(s)
    | @crossing.Overflow(s)
    | @identify.InvalidReading(s)
    | @identify.NotObservable(s)
    | @identify.BadFit(s)
    | @section.InvalidContour(s)
    | @section.InvalidDimensions(s)
    | @section.UnsupportedAxis(s)
    | @section.InvalidStress(s)
    | @refine.InvalidSplit(s)
    | @refine.ModeTracking(s)
    | @refine.PrecisionLimit(s)
    | @exchange.BadMesh(s)
    | @exchange.Assignment(s)
    | @exchange.ExportError(s)
    | @study.InvalidStudy(s)
    | @study.InvalidRoute(s)
    | @study.NumericalStudy(s)
    | @study.StudyLimit(s)
    | @algebra.InvalidMatrix(s)
    | @algebra.PrecisionLoss(s)
    | @frame.InvalidModel(s)
    | @frame.InvalidLoad(s)
    | @frame.InvalidStation(s)
    | @frame.Mechanism(s)
    | @frame.Numerical(s)
    | @dynamics.DynamicLimit(s)
    | @dynamics.InvalidExcitation(s)
    | @dynamics.InvalidMass(s)
    | @dynamics.DynamicNumerical(s)
    | @dynamics.ParameterError(s) => s
    @algebra.NotPositive(i) =>
      "singular or indefinite system at reduced degree \{i}"
    _ => e.to_string()
  }
}

///|
/// Keep the public request depth bound independent of the stack-safe RC3 parser.
/// Quoted delimiters and escaped quotes are not structural nesting.
fn check_json_depth(text : String) -> Unit raise InputError {
  let mut depth = 0
  let mut quoted = false
  let mut escaped = false
  for ch in text.iter() {
    if quoted {
      if escaped {
        escaped = false
      } else if ch == '\\' {
        escaped = true
      } else if ch == '"' {
        quoted = false
      }
    } else if ch == '"' {
      quoted = true
    } else if ch == '{' || ch == '[' {
      depth = depth + 1
      guard depth <= 48 else { raise Input("JSON nesting limit exceeded") }
    } else if ch == '}' || ch == ']' {
      depth = depth - 1
    }
  }
}

///|
#export_name("analyze")
pub fn analyze(text : String) -> String {
  let answer : Json = try {
    guard text.length() <= 16777216 else { raise Input("job is too large") }
    check_json_depth(text)
    let json = @json.parse(text, reject_duplicate_keys=true)
    guard json is Object(obj) else { raise Input("expected a JSON object") }
    let result = execute(obj)
    { "ok": true, "result": result }
  } catch {
    e => { "ok": false, "error": Json(describe(e)) }
  }
  answer.stringify()
}
