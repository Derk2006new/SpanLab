///|
/// A uniformly distributed block moving behind the reference position.
/// Blocks can overlap. Intensity is force per unit path length.
#derive(ToJson, FromJson)
pub(all) struct Block {
  offset : Double
  extent : Double
  intensity : Double
}

///|
pub extend Block with ToJson::{to_json}

///|
pub extend Block with @json.FromJson::{from_json}

///|
/// Quartic response stored as its derivative and value at x0. The
/// derivative need not be continuous at a boundary, even though the value is.
#derive(ToJson)
pub(all) struct SweepPiece {
  initial : Double
  slope : Cubic
}

///|
pub extend SweepPiece with ToJson::{to_json}

///|
#derive(ToJson)
pub(all) struct BlockTrack {
  minimum : Peak
  maximum : Peak
  pieces : Array[SweepPiece]
  closure : Double
}

///|
pub extend BlockTrack with ToJson::{to_json}

///|
#derive(ToJson)
pub(all) struct Sweep {
  length : Double
  finish : Double
  events : Array[Double]
  baseline : Array[Double]
  probes : Array[Probe]
  tracks : Array[BlockTrack]
}

///|
pub extend Sweep with ToJson::{to_json}

///|
fn edges(blocks : Array[Block]) -> Array[Axle] raise StudyError {
  guard !blocks.is_empty() && blocks.length() <= 128 else {
    raise StudyLimit("a distributed passage needs 1..128 blocks")
  }
  let out : Array[Axle] = []
  for i, b in blocks {
    let end = checked(b.offset + b.extent)
    guard (i > 0 || b.offset == 0.0) &&
      b.offset >= 0.0 &&
      b.extent > 0.0 &&
      end > b.offset &&
      finite(b.intensity) &&
      b.intensity > 0.0 else {
      raise InvalidStudy(
        "first edge must start at zero, with positive extent and intensity",
      )
    }
    out.push({ offset: b.offset, weight: b.intensity, })
    out.push({ offset: end, weight: -b.intensity, })
  }
  out
}

///|
/// Simpson integration of a cubic on a partial interval is exact up to
/// roundoff and avoids subtraction of two large primitive values.
fn Cubic::area_until(self : Cubic, t : Double) -> Double raise StudyError {
  let mean = self.at_t(-1.0) / 6.0 +
    self.at_t((t - 1.0) * 0.5) * (2.0 / 3.0) +
    self.at_t(t) / 6.0
  checked((self.x1 - self.x0) * (0.5 * (1.0 + t)) * mean)
}

///|
pub fn SweepPiece::value(self : SweepPiece, x : Double) -> Double raise Error {
  let p = self.slope
  guard x >= p.x0 && x <= p.x1 && p.x1 > p.x0 && finite(x) else {
    raise InvalidStudy("coordinate outside sweep piece")
  }
  let t = 2.0 * ((x - p.x0) / (p.x1 - p.x0)) - 1.0
  checked(self.initial + p.area_until(t))
}

///|
/// The extrema of the integrated response occur at edge events or
/// zeros of the slope. Split each cubic at its own stationary points
/// before bisection. A repeated zero is included as a candidate too.
fn Cubic::turns(self : Cubic) -> Array[Double] raise StudyError {
  let partitions = self.stationary()
  partitions.push(1.0)
  let mut start = -1.0
  let out = []
  for end in partitions {
    let left = self.at_t(start)
    let right = self.at_t(end)
    if left != 0.0 && right != 0.0 && (left < 0.0) != (right < 0.0) {
      let mut a = start
      let mut b = end
      for _ in 0..<60 {
        let mid = (a + b) * 0.5
        if mid == a || mid == b {
          break
        }
        let y = self.at_t(mid)
        if y == 0.0 {
          a = mid
          b = mid
          break
        }
        if (y < 0.0) == (left < 0.0) {
          a = mid
        } else {
          b = mid
        }
      }
      out.push(0.5 * (a + b))
    }
    out.push(end)
    start = end
  }
  out
}

///|
fn integrate_edges(derivative : Track, base : Double) -> BlockTrack raise Error {
  let first : Peak = { position: 0.0, value: checked(base), side: "at", }
  let limits : Limits = { low: first, high: first, }
  let pieces : Array[SweepPiece] = []
  let mut sum = 0.0
  let mut correction = 0.0
  let mut magnitude = 0.0
  for p in derivative.pieces {
    let initial = checked(base + sum)
    pieces.push({ initial, slope: p, })
    let scale = p.c0.abs().max(p.c1.abs()).max(p.c2.abs()).max(p.c3.abs())
    magnitude = checked(magnitude + (p.x1 - p.x0) * scale)
    for t in p.turns() {
      let position = if t == 1.0 {
        p.x1
      } else {
        p.x0 + (p.x1 - p.x0) * (0.5 * (t + 1.0))
      }
      let value = checked(initial + p.area_until(t))
      limits.accept({ position, value, side: "at", }, magnitude)
    }
    let term = p.area_until(1.0) - correction
    let next = checked(sum + term)
    correction = next - sum - term
    sum = next
  }
  // The distributed load is fully off the path at the end of travel.
  guard sum.abs() <= 1.0e-9 * magnitude else {
    raise NumericalStudy("unresolved block edges cause nonzero passage closure")
  }
  { minimum: limits.low, maximum: limits.high, pieces, closure: sum, }
}

///|
/// The derivative with respect to travel of a boxcar integral is the
/// difference of the influence line at its leading and trailing edges.
/// Compiling the edges on one knot partition permits arbitrary overlap.
pub fn Influence::sweep(
  self : Influence,
  blocks : Array[Block],
  baseline~ : Array[Double] = [],
) -> Sweep raise Error {
  let pair = edges(blocks)
  let (paths, events) = paths_and_events(self.knots, pair)
  let cells = events.length().to_int64() * self.probes.length().to_int64()
  guard cells <= 262144L && cells * paths.length().to_int64() <= 8388608L else {
    raise StudyLimit("distributed passage budget exceeded")
  }
  for i in 0..<blocks.length() {
    for j, x in paths[2 * i].marks {
      guard x < paths[2 * i + 1].marks[j] else {
        raise NumericalStudy("block vanishes at path resolution")
      }
    }
  }
  let base = if baseline.is_empty() {
    Array::make(self.probes.length(), 0.0)
  } else {
    baseline.copy()
  }
  guard base.length() == self.probes.length() else {
    raise InvalidStudy("baseline dimension mismatch")
  }
  let tracks = []
  for i, segments in self.segments {
    let derivative = train_track(
      segments,
      self.ordinates[i],
      paths,
      events,
      0.0,
    )
    tracks.push(integrate_edges(derivative, base[i]))
  }
  {
    length: self.length(),
    finish: events[events.length() - 1],
    events,
    tracks,
    baseline: base,
    probes: self.probes.copy(),
  }
}

///|
pub fn Sweep::sample(
  self : Sweep,
  position : Double,
) -> Array[Double] raise Error {
  guard finite(position) && self.events.length() >= 2 else {
    raise InvalidStudy("invalid sweep position or events")
  }
  if position <= 0.0 || position >= self.finish {
    return self.baseline.copy()
  }
  let k = lower_bound(self.events, position)
  let out = []
  for track in self.tracks {
    guard k > 0 && k <= track.pieces.length() else {
      raise InvalidStudy("inconsistent sweep dimensions")
    }
    out.push(track.pieces[k - 1].value(position))
  }
  out
}

///|
/// Materialize a distributed passage as ordinary member loads for a
/// completely separate static replay. Clip each patch to each traversed
/// member, preserving global load direction on reverse and inclined legs.
pub fn block_load(
  model : @frame.Model,
  path : Array[Leg],
  blocks : Array[Block],
  position : Double,
  fx~ : Double = 0.0,
  fy~ : Double = -1.0,
) -> @frame.Load raise Error {
  guard finite(position) else { raise InvalidStudy("invalid patch position") }
  ignore(edges(blocks))
  let parts = intervals(model, path, [], fx, fy)
  let load = @frame.empty_load()
  for b in blocks {
    let front = checked(position - b.offset)
    let back = checked(front - b.extent)
    for p in parts {
      let a = p.x0.max(back)
      let z = p.x1.min(front)
      if z <= a {
        continue
      }
      let along = fn(x : Double) {
        if x == p.x0 {
          p.local0
        } else if x == p.x1 {
          p.local1
        } else {
          p.local0 + (x - p.x0) / (p.x1 - p.x0) * (p.local1 - p.local0)
        }
      }
      let x = along(a)
      let y = along(z)
      guard x != y else { raise NumericalStudy("unresolved patch overlap") }
      let qx = checked(p.px * b.intensity)
      let qy = checked(p.py * b.intensity)
      load.lines.push({
        bar: p.bar,
        x0: x.min(y),
        x1: x.max(y),
        qx0: qx,
        qx1: qx,
        qy0: qy,
        qy1: qy,
      })
      guard load.lines.length() <= 16384 else {
        raise StudyLimit("too many block overlaps")
      }
    }
  }
  load
}
