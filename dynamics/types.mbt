///|
pub(all) suberror DynamicError {
  InvalidMass(String)
  InvalidExcitation(String)
  ParameterError(String)
  DynamicLimit(String)
  DynamicNumerical(String)
}

///|
/// Inertial coordinates after eliminating massless unconstrained DOFs.
/// The i-th row of lifting maps reduced displacements to physical DOF i.
/// The same work-conjugate map transposes forces into reduced coordinates.
struct System {
  physical : Int32
  active : Array[Int32]
  lifting : Array[Double]
  free : Array[Int32]
  hinges : Array[Int32]
  m : Array[Double]
  k : Array[Double]
  bx : Array[Double]
  by : Array[Double]
  mx : Double
  my : Double
}

///|
/// Number of positive-inertia degrees of freedom. This includes any
/// independent rotational coordinates on massive beams with end releases.
pub fn System::dimension(self : System) -> Int32 {
  self.active.length()
}

///|
/// Order of the entries in Mode.hinge_rotations. 2*m denotes end a of
/// member m, 2*m+1 denotes its end b. Massless beams need no extra DOF.
pub fn System::hinge_ends(self : System) -> Array[Int32] {
  self.hinges.copy()
}

///|
/// Total physical mass for rigid translations, including restrained nodes.
pub fn System::total_mass(self : System) -> (Double, Double) {
  (self.mx, self.my)
}

///|
pub fn System::condensed_dofs(self : System) -> Array[Int32] {
  let result = []
  for i in self.free {
    if i < self.physical && !self.active.contains(i) {
      result.push(i)
    }
  }
  result
}

///|
/// Mass-normalized mode. Sign is fixed by the component of largest
/// magnitude over nodes and internal hinges. In a repeated eigenspace
/// individual mode shapes are not unique; use sums over the cluster.
#derive(ToJson)
pub(all) struct Mode {
  frequency_hz : Double
  omega : Double
  shape : Array[Double]
  hinge_rotations : Array[Double]
  participation_x : Double
  participation_y : Double
  effective_x : Double
  effective_y : Double
  cumulative_x : Double
  cumulative_y : Double
  residual : Double
}

///|
/// Rayleigh coefficients in C=alpha*M+beta*K. The samples start at t=0;
/// acceleration records may be empty for an axis with no base motion.
#derive(FromJson, ToJson)
pub(all) struct HistoryInput {
  dt : Double
  alpha : Double
  beta : Double
  loads : Array[Excitation]
  base_x : Array[Double]
  base_y : Array[Double]
  probes : Array[Int32]
}

///|
#derive(FromJson, ToJson)
pub(all) struct Excitation {
  dof : Int32
  values : Array[Double]
}

///|
/// Displacements and velocities are relative to support motion. Only
/// translational probes add base acceleration to the absolute signal.
#derive(ToJson)
pub(all) struct Trace {
  dof : Int32
  displacement : Array[Double]
  velocity : Array[Double]
  acceleration : Array[Double]
  absolute_acceleration : Array[Double]
}

///|
/// Discrete energy audit. The external work includes base inertia forces.
/// Work and dissipation use the same trapezoidal rule as the integrator.
#derive(ToJson)
pub(all) struct History {
  time : Array[Double]
  traces : Array[Trace]
  kinetic : Array[Double]
  elastic : Array[Double]
  work : Array[Double]
  dissipated : Array[Double]
  max_balance_error : Double
}

///|
/// In-phase cosine loads with independent frequency and observation grids.
#derive(FromJson, ToJson)
pub(all) struct SweepInput {
  frequencies_hz : Array[Double]
  alpha : Double
  beta : Double
  loads : Array[@frame.Nodal]
  probes : Array[Int32]
}

///|
/// Re{(real+i*imag)*exp(i*omega*t)}; phases are radians in [-pi,pi].
#derive(ToJson)
pub(all) struct Harmonic {
  frequency_hz : Double
  real : Array[Double]
  imag : Array[Double]
  amplitudes : Array[Double]
  phases : Array[Double]
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn valid(values : Array[Double]) -> Bool {
  for x in values {
    if !finite(x) {
      return false
    }
  }
  true
}

///|
fn check_numeric(values : Array[Double]) -> Unit raise DynamicError {
  guard valid(values) else {
    raise DynamicNumerical("physical quantity is outside floating-point range")
  }
}

///|
pub extend Mode with ToJson::{to_json}

///|
pub extend HistoryInput with ToJson::{to_json}

///|
pub extend HistoryInput with @json.FromJson::{from_json}

///|
pub extend Excitation with ToJson::{to_json}

///|
pub extend Excitation with @json.FromJson::{from_json}

///|
pub extend Trace with ToJson::{to_json}

///|
pub extend History with ToJson::{to_json}

///|
pub extend SweepInput with ToJson::{to_json}

///|
pub extend SweepInput with @json.FromJson::{from_json}

///|
pub extend Harmonic with ToJson::{to_json}
