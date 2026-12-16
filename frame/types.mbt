///|
/// Coordinates must share the member length unit.
pub(all) struct Node {
  x : Double
  y : Double
} derive(ToJson, FromJson)

///|
/// Prismatic member. The local x axis points from a to b. A truss has only
/// axial strain energy. A released beam retains bending between its pins.
pub(all) struct Member {
  a : Int32
  b : Int32
  e : Double
  area : Double
  inertia : Double
  density : Double
  truss : Bool
  release_a : Bool
  release_b : Bool
} derive(ToJson, FromJson)

///|
/// Prescribed displacement in global coordinates, including settlements.
pub(all) struct Support {
  dof : Int32
  value : Double
} derive(ToJson, FromJson)

///|
/// Translational or rotational spring to a stationary ground point.
pub(all) struct Spring {
  dof : Int32
  k : Double
} derive(ToJson, FromJson)

///|
/// Node i owns the global degrees of freedom 3*i (x), 3*i+1 (y),
/// and 3*i+2 (counterclockwise rotation). All indices start at zero.
pub(all) struct Model {
  nodes : Array[Node]
  members : Array[Member]
  supports : Array[Support]
  springs : Array[Spring]
} derive(ToJson, FromJson)

///|
/// Global force or moment conjugate to the selected degree of freedom.
pub(all) struct Nodal {
  dof : Int32
  value : Double
} derive(ToJson, FromJson)

///|
/// Local point force. The distance x from end a is dimensional, not a ratio.
pub(all) struct Point {
  bar : Int32
  x : Double
  px : Double
  py : Double
} derive(ToJson, FromJson)

///|
/// Local force per unit length interpolated linearly over [x0,x1].
pub(all) struct Line {
  bar : Int32
  x0 : Double
  x1 : Double
  qx0 : Double
  qx1 : Double
  qy0 : Double
  qy1 : Double
} derive(ToJson, FromJson)

///|
/// Uniform free axial strain, for example expansion coefficient times a
/// temperature change. Positive values produce extension when unrestrained.
pub(all) struct Strain {
  bar : Int32
  value : Double
} derive(ToJson, FromJson)

///|
pub(all) struct Load {
  nodal : Array[Nodal]
  points : Array[Point]
  lines : Array[Line]
  strains : Array[Strain]
} derive(ToJson, FromJson)

///|
/// The end forces are in local order [ax,ay,ma,bx,by,mb]. Reactions include
/// the actions of both prescribed restraints and springs on the structure.
pub(all) struct Solution {
  displacements : Array[Double]
  reactions : Array[Double]
  ends : Array[Array[Double]]
  local_displacements : Array[Array[Double]]
  residual : Double
  balance : Array[Double]
} derive(ToJson)

///|
/// Local section values. Positive axial force denotes tension, moment is
/// positive for sagging, and shear is dM/dx away from point loads.
pub(all) struct Section {
  axial : Double
  shear : Double
  moment : Double
  u : Double
  v : Double
  rotation : Double
} derive(ToJson)

///|
pub(all) suberror FrameError {
  InvalidModel(String)
  InvalidLoad(String)
  InvalidStation(String)
  Mechanism(String)
  Numerical(String)
}

///|
pub fn empty_load() -> Load {
  { nodal: [], points: [], lines: [], strains: [], }
}

///|
pub extend Node with ToJson::{to_json}

///|
pub extend Node with @json.FromJson::{from_json}

///|
pub extend Member with ToJson::{to_json}

///|
pub extend Member with @json.FromJson::{from_json}

///|
pub extend Support with ToJson::{to_json}

///|
pub extend Support with @json.FromJson::{from_json}

///|
pub extend Spring with ToJson::{to_json}

///|
pub extend Spring with @json.FromJson::{from_json}

///|
pub extend Model with ToJson::{to_json}

///|
pub extend Model with @json.FromJson::{from_json}

///|
pub extend Nodal with ToJson::{to_json}

///|
pub extend Nodal with @json.FromJson::{from_json}

///|
pub extend Point with ToJson::{to_json}

///|
pub extend Point with @json.FromJson::{from_json}

///|
pub extend Line with ToJson::{to_json}

///|
pub extend Line with @json.FromJson::{from_json}

///|
pub extend Strain with ToJson::{to_json}

///|
pub extend Strain with @json.FromJson::{from_json}

///|
pub extend Load with ToJson::{to_json}

///|
pub extend Load with @json.FromJson::{from_json}

///|
pub extend Solution with ToJson::{to_json}

///|
pub extend Section with ToJson::{to_json}
