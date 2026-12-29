///|
pub(all) suberror StudyError {
  InvalidStudy(String)
  InvalidRoute(String)
  NumericalStudy(String)
  StudyLimit(String)
}

///|
/// For 'displacement' and 'reaction', index selects a global DOF, x=0.
/// For 'axial', 'shear', 'moment', 'u', 'v' and 'rotation', index selects
/// a member and x is the dimensional distance from its local start.
/// right=true includes the force at a cut in the left free body.
#derive(FromJson, ToJson)
pub(all) struct Probe {
  name : String
  kind : String
  index : Int32
  x : Double
  right : Bool
}

///|
#derive(FromJson, ToJson)
pub(all) struct Case {
  name : String
  load : @frame.Load
}

///|
/// The signed coefficient for the load case named by source.
#derive(FromJson, ToJson)
pub(all) struct Factor {
  source : String
  scale : Double
}

///|
#derive(FromJson, ToJson)
pub(all) struct Combination {
  name : String
  factors : Array[Factor]
}

///|
/// The governing row and its name. Ties keep the first requested row.
#derive(ToJson)
pub(all) struct Control {
  name : String
  index : Int32
  value : Double
}

///|
/// values[row][column] has the units of probes[column]. Each row is a
/// simultaneous solution. Independent column extremes need not coexist.
#derive(ToJson)
pub(all) struct Envelope {
  names : Array[String]
  probes : Array[Probe]
  values : Array[Array[Double]]
  minima : Array[Control]
  maxima : Array[Control]
}

///|
/// The member is traversed b -> a if reverse is true.
#derive(FromJson, ToJson)
pub(all) struct Leg {
  bar : Int32
  reverse : Bool
}

///|
/// Distance behind the lead axle, and a positive multiplier of the
/// specified global load vector (by default the downward unit force).
#derive(FromJson, ToJson)
pub(all) struct Axle {
  offset : Double
  weight : Double
}

///|
/// On the open interval x0 < x < x1 write t = 2*(x-x0)/(x1-x0)-1.
/// Then response = c0 + c1*t + c2*t^2 + c3*t^3. Centering and scaling
/// keep narrow wheel spacings and long routes on the same footing.
#derive(ToJson)
pub(all) struct Cubic {
  x0 : Double
  x1 : Double
  c0 : Double
  c1 : Double
  c2 : Double
  c3 : Double
}

///|
/// side is "at" for an attained value, "before" or "after" for a
/// one-sided limit in the direction of vehicle travel.
#derive(ToJson)
pub(all) struct Peak {
  position : Double
  value : Double
  side : String
}

///|
/// There is one more event value than polynomial pieces. Retaining event
/// values independently distinguishes a jump from a very steep slope.
#derive(ToJson)
pub(all) struct Track {
  minimum : Peak
  maximum : Peak
  pieces : Array[Cubic]
  values : Array[Double]
  integral : Double
}

///|
/// length is the route length, finish the lead-axle position at last exit.
/// events and all track coordinates use distance, not elapsed time.
#derive(ToJson)
pub(all) struct Passage {
  length : Double
  finish : Double
  probes : Array[Probe]
  baseline : Array[Double]
  events : Array[Double]
  tracks : Array[Track]
}

///|
fn finite(v : Double) -> Bool {
  !v.is_nan() && !v.is_inf()
}

///|
fn checked(v : Double) -> Double raise StudyError {
  guard finite(v) else {
    raise NumericalStudy("nonfinite response or coefficient")
  }
  v
}

///|
fn unique_name(
  names : Map[String, Int32],
  name : String,
  idx : Int32,
) -> Unit raise StudyError {
  guard name.trim().length() > 0 else {
    raise InvalidStudy("case, combination and probe names must be nonempty")
  }
  guard !names.contains(name) else {
    raise InvalidStudy("duplicate name: " + name)
  }
  names[name] = idx
}

///|
pub extend Probe with ToJson::{to_json}

///|
pub extend Probe with @json.FromJson::{from_json}

///|
pub extend Case with ToJson::{to_json}

///|
pub extend Case with @json.FromJson::{from_json}

///|
pub extend Factor with ToJson::{to_json}

///|
pub extend Factor with @json.FromJson::{from_json}

///|
pub extend Combination with ToJson::{to_json}

///|
pub extend Combination with @json.FromJson::{from_json}

///|
pub extend Leg with ToJson::{to_json}

///|
pub extend Leg with @json.FromJson::{from_json}

///|
pub extend Axle with ToJson::{to_json}

///|
pub extend Axle with @json.FromJson::{from_json}

///|
pub extend Control with ToJson::{to_json}

///|
pub extend Envelope with ToJson::{to_json}

///|
pub extend Cubic with ToJson::{to_json}

///|
pub extend Peak with ToJson::{to_json}

///|
pub extend Track with ToJson::{to_json}

///|
pub extend Passage with ToJson::{to_json}
