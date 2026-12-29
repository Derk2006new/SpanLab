///|
/// A family of responses on the same mesh and modal basis.
#derive(ToJson)
pub(all) struct Summary {
  speed : Double
  samples : Int32
  exit_time : Double
  indicators : Array[Indicator]
}

///|
pub extend Summary with ToJson::{to_json}

///|
#derive(ToJson)
pub(all) struct Survey {
  runs : Array[Summary]
  governing : Array[Int32]
  frequencies_hz : Array[Double]
}

///|
pub extend Survey with ToJson::{to_json}

///|
/// Only the requested speeds are searched. No continuous resonance
/// search is implied. Discard individual histories between speeds.
pub fn Bridge::scan(self : Bridge, runs : Array[Run]) -> Survey raise Error {
  guard !runs.is_empty() && runs.length() <= 128 else {
    raise BadCrossing("specify 1..128 trial speeds")
  }
  let mut work = 0L
  let mut transitions = 0L
  for i, r in runs {
    guard i == 0 || r.speed > runs[i - 1].speed else {
      raise BadCrossing("trial speeds must increase strictly")
    }
    let spans = self.grid(r)
    for g in spans {
      work += g.steps.to_int64() *
        self.dofs.length().to_int64() *
        self.modes.length().to_int64()
    }
    transitions += spans.length().to_int64() * self.modes.length().to_int64()
    guard work <= 32000000L && transitions <= 65536L else {
      raise Resolution(
        "reduce the number of trial speeds or the retained modes",
      )
    }
  }
  let summaries : Array[Summary] = []
  let governing = Array::make(self.dofs.length(), 0)
  for i, r in runs {
    let response = self.run(r)
    summaries.push({
      speed: r.speed,
      samples: response.time.length(),
      exit_time: response.exit_time,
      indicators: response.indicators,
    })
    for j, indicator in response.indicators {
      let previous = summaries[governing[j]].indicators[j]
      if indicator.signed_peak.abs() > previous.signed_peak.abs() {
        governing[j] = i
      }
    }
  }
  {
    runs: summaries,
    governing,
    frequencies_hz: self.modes.map(m => m.frequency_hz),
  }
}

///|
/// For a fixed spatial model, compare successive time grids by re-running
/// the passage. The modal static defect compares retained modes against the
/// full finite-element response and is independent of this peak check.
#derive(ToJson)
pub(all) struct PeakCheck {
  coarse : Summary
  fine : Summary
  max_change : Array[Double]
  peak_time_change : Array[Double]
}

///|
pub extend PeakCheck with ToJson::{to_json}

///|
pub fn Bridge::check_peaks(self : Bridge, run : Run) -> PeakCheck raise Error {
  let coarse = self.run(run)
  let mut step = 0.0
  for i in 1..<coarse.time.length() {
    step = step.max(coarse.time[i] - coarse.time[i - 1])
  }
  let fine = self.run({ ..run, dt: step * 0.5, })
  let delta = []
  let shift = []
  for j, a in coarse.indicators {
    let b = fine.indicators[j]
    delta.push(number(a.signed_peak.abs() - b.signed_peak.abs()).abs())
    shift.push((a.peak_time - b.peak_time).abs())
  }
  {
    coarse: {
      speed: run.speed,
      samples: coarse.time.length(),
      exit_time: coarse.exit_time,
      indicators: coarse.indicators,
    },
    fine: {
      speed: run.speed,
      samples: fine.time.length(),
      exit_time: fine.exit_time,
      indicators: fine.indicators,
    },
    max_change: delta,
    peak_time_change: shift,
  }
}
