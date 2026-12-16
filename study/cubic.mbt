///|
/// Fit four ordinates at 1/8, 3/8, 5/8 and 7/8 of an open interval.
/// Only interior ordinates are used; a cut shear can jump at either end.
fn fit_piece(
  x0 : Double,
  x1 : Double,
  a : Double,
  b : Double,
  c : Double,
  d : Double,
) -> Cubic raise StudyError {
  let even_out = 0.5 * a + 0.5 * d
  let even_in = 0.5 * b + 0.5 * c
  let odd_out = (d - a) / 1.5
  let odd_in = (c - b) * 2.0
  let c2 = checked(2.0 * (even_out - even_in))
  let c3 = checked(2.0 * (odd_out - odd_in))
  {
    x0,
    x1,
    c0: checked(even_in - c2 / 16.0),
    c1: checked(odd_in - c3 / 16.0),
    c2,
    c3,
  }
}

///|
fn Cubic::at_t(self : Cubic, t : Double) -> Double raise StudyError {
  checked(((self.c3 * t + self.c2) * t + self.c1) * t + self.c0)
}

///|
/// Evaluate a polynomial piece including its endpoint limits. For the
/// physical load exactly at a joint use Passage::sample instead.
pub fn Cubic::value(self : Cubic, x : Double) -> Double raise Error {
  guard finite(x) && self.x0 <= x && x <= self.x1 && self.x1 > self.x0 else {
    raise InvalidStudy("coordinate outside polynomial piece")
  }
  self.at_t(2.0 * ((x - self.x0) / (self.x1 - self.x0)) - 1.0)
}

///|
/// For a quadratic derivative use the q-formula to preserve a root near
/// zero when the other root is very large. Scale before forming b*b.
fn Cubic::stationary(self : Cubic) -> Array[Double] {
  let scale = self.c1.abs().max(self.c2.abs()).max(self.c3.abs())
  if scale == 0.0 {
    return []
  }
  let a = 3.0 * (self.c3 / scale)
  let b = 2.0 * (self.c2 / scale)
  let c = self.c1 / scale
  let roots = []
  if a == 0.0 {
    if b != 0.0 {
      let r = -c / b
      if r > -1.0 && r < 1.0 {
        roots.push(r)
      }
    }
    return roots
  }
  let discriminant = b * b - 4.0 * a * c
  if discriminant <= 0.0 {
    // A repeated root is stationary but cannot be a strict extremum.
    return roots
  }
  let s = discriminant.sqrt()
  let q = if b >= 0.0 { -0.5 * (b + s) } else { -0.5 * (b - s) }
  let first = q / a
  let second = c / q
  if first > -1.0 && first < 1.0 {
    roots.push(first)
  }
  if second > -1.0 && second < 1.0 && second != first {
    roots.push(second)
  }
  roots.sort()
  roots
}

///|
priv struct Limits {
  mut low : Peak
  mut high : Peak
}

///|
fn Limits::accept(self : Limits, p : Peak, scale : Double) -> Unit {
  // An exact event is preferable to the fit's noisy one-sided evaluation
  // of the same continuous response. Never erase a resolved jump.
  let tol = 32.0 * 2.220446049250313e-16 * scale
  let dl = p.value - self.low.value
  if dl < -tol || (dl.abs() <= tol && p.side == "at" && self.low.side != "at") {
    self.low = p
  }
  let dh = p.value - self.high.value
  if dh > tol || (dh.abs() <= tol && p.side == "at" && self.high.side != "at") {
    self.high = p
  }
}

///|
fn finish_track(
  pieces : Array[Cubic],
  values : Array[Double],
) -> Track raise StudyError {
  let initial : Peak = {
    position: pieces[0].x0,
    value: checked(values[0]),
    side: "at",
  }
  let limits : Limits = { low: initial, high: initial, }
  let mut area = 0.0
  let mut correction = 0.0
  for i, seg in pieces {
    let width = seg.x1 - seg.x0
    let scale = seg.c0
      .abs()
      .max(seg.c1.abs())
      .max(seg.c2.abs())
      .max(seg.c3.abs())
    limits.accept(
      { position: seg.x0, value: seg.at_t(-1.0), side: "after", },
      scale,
    )
    for t in seg.stationary() {
      let position = seg.x0 + width * ((1.0 + t) * 0.5)
      if position > seg.x0 && position < seg.x1 {
        limits.accept({ position, value: seg.at_t(t), side: "at", }, scale)
      }
    }
    limits.accept(
      { position: seg.x1, value: seg.at_t(1.0), side: "before", },
      scale,
    )
    limits.accept(
      { position: seg.x1, value: checked(values[i + 1]), side: "at", },
      scale,
    )
    let term = checked(width * (seg.c0 + seg.c2 / 3.0)) - correction
    let next = checked(area + term)
    correction = next - area - term
    area = next
  }
  { minimum: limits.low, maximum: limits.high, pieces, values, integral: area, }
}

///|
/// First event >= x. If x is strictly between two events, its piece
/// index is the returned index minus one.
fn lower_bound(events : Array[Double], x : Double) -> Int32 {
  let mut lo = 0
  let mut hi = events.length()
  while lo < hi {
    let k = lo + (hi - lo) / 2
    if events[k] < x {
      lo = k + 1
    } else {
      hi = k
    }
  }
  lo
}

///|
/// Each query uses a binary search for its interval. The side selector
/// only changes values at events; outside the passage the base loads act.
pub fn Passage::sample(
  self : Passage,
  position : Double,
  side~ : String = "at",
) -> Array[Double] raise Error {
  guard finite(position) &&
    (side == "at" || side == "before" || side == "after") else {
    raise InvalidStudy(
      "expected a finite position and side at, before or after",
    )
  }
  let n = self.events.length()
  guard n >= 2 && self.tracks.length() == self.baseline.length() else {
    raise InvalidStudy("invalid or modified passage dimensions")
  }
  let k = lower_bound(self.events, position)
  if k == n ||
    position < self.events[0] ||
    (k == 0 && side == "before") ||
    (k == n - 1 && position == self.events[k] && side == "after") {
    return self.baseline.copy()
  }
  let event = position == self.events[k]
  let row = []
  for track in self.tracks {
    guard track.pieces.length() == n - 1 && track.values.length() == n else {
      raise InvalidStudy("inconsistent passage observations")
    }
    if event && side == "at" {
      row.push(track.values[k])
    } else {
      let i = if event && side == "after" { k } else { k - 1 }
      guard i >= 0 && i < n - 1 else {
        raise InvalidStudy("inconsistent event coordinates")
      }
      row.push(track.pieces[i].value(position))
    }
  }
  row
}

///|
/// Integrate a response over a subinterval without treating the jumps
/// as ramps. Three-point Simpson quadrature is exact on each cubic.
pub fn Passage::integrate(
  self : Passage,
  x0 : Double,
  x1 : Double,
) -> Array[Double] raise Error {
  guard x0 >= 0.0 && x1 <= self.finish && x1 >= x0 && finite(x1) else {
    raise InvalidStudy("integration bounds outside passage")
  }
  let results = []
  for track in self.tracks {
    let mut total = 0.0
    let mut carry = 0.0
    for piece in track.pieces {
      let a = piece.x0.max(x0)
      let b = piece.x1.min(x1)
      if b <= a {
        continue
      }
      let width = b - a
      let ta = 2.0 * ((a - piece.x0) / (piece.x1 - piece.x0)) - 1.0
      let tb = 2.0 * ((b - piece.x0) / (piece.x1 - piece.x0)) - 1.0
      let mean = piece.at_t(ta) / 6.0 +
        piece.at_t(tb) / 6.0 +
        piece.at_t((ta + tb) / 2.0) * (2.0 / 3.0)
      let y = width * mean - carry
      let next = checked(total + y)
      carry = next - total - y
      total = next
    }
    results.push(total)
  }
  results
}
