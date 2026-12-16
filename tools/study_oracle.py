"""Check the distributed CLI against beam statics and a force-method redundant.

The reference uses equilibrium and a closed-form Green function. It never
assembles element matrices and never fits a cubic to the solver's output.
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import shutil

import numpy as np
import scipy
from scipy.optimize import minimize_scalar


ROOT = Path(__file__).resolve().parents[1]
E, I = 120_000.0, 0.25
ATOL, RTOL = 2e-9, 2e-9


def call(job, reject=False):
    run = subprocess.run([shutil.which("node") or "node", "tools/run.mjs"], cwd=ROOT, encoding="utf8",
                         input=json.dumps(job, allow_nan=False), capture_output=True, timeout=30)
    if reject:
        if not run.returncode or not run.stderr.strip():
            raise AssertionError("expected explicit invalid job rejection")
        return
    if run.returncode:
        raise RuntimeError(run.stderr)
    return json.loads(run.stdout)


def load(points=()):
    return {"nodal": [], "points": [dict(bar=0, x=x, px=0, py=-w) for x, w in points],
            "lines": [], "strains": []}


def model(length, redundant=None, level=0.0):
    locations = [0.0, length] if redundant is None else [0.0, redundant, length]
    members = [dict(a=i, b=i+1, e=E, area=2.0, inertia=I, density=0.0,
                    truss=False, release_a=redundant is None, release_b=redundant is None)
               for i in range(len(locations)-1)]
    supports = [dict(dof=0, value=0)] + [dict(dof=3*i+1, value=level) for i in range(len(locations))]
    return dict(nodes=[dict(x=x, y=0.0) for x in locations], members=members,
                springs=[], supports=supports)


def probes(cut, redundant):
    k = int(redundant is not None and cut > redundant)
    x = cut - redundant if k else cut
    result = [dict(name="left", kind="reaction", index=1, x=0, right=True)]
    for name in ("moment", "shear", "v", "rotation"):
        result.append(dict(name=name, kind=name, index=k, x=x, right=True))
    if redundant is not None:
        result.append(dict(name="middle", kind="reaction", index=4, x=0, right=True))
    return result


def point(length, cut, contact, side=0):
    """Unit downward point force on a pin/roller beam; local shear after the cut."""
    a, b, x = contact, length-contact, cut
    left = b / length
    moment = left*x - max(x-a, 0.0)
    included = side <= 0 if abs(x-a) < 1e-12 else a < x
    shear = left - int(included)
    if x <= a:
        factor = -b/(6*length*E*I)
        v = factor*x*(length**2-b*b-x*x)
        slope = factor*(length**2-b*b-3*x*x)
    else:
        z = length-x
        factor = -a/(6*length*E*I)
        v = factor*z*(length**2-a*a-z*z)
        slope = -factor*(length**2-a*a-3*z*z)
    return left, moment, shear, v, slope


def analytical(length, cut, redundant, reverse, train):
    """Force method: replace the intermediate support with its reaction,
    chosen so the resulting deflection there vanishes.
    """
    if redundant is not None:
        unit_middle = point(length, redundant, redundant)[3]
        correction = point(length, cut, redundant)

    def response(front, side=0):
        total = [0.0] * (6 if redundant is not None else 5)
        for offset, weight in train:
            u = front - offset
            if abs(u) < 1e-12:
                if side < 0:
                    continue
                u = 0.0
            if abs(u-length) < 1e-12:
                if side > 0:
                    continue
                u = length
            if not 0 <= u <= length:
                continue
            pos = length-u if reverse else u
            raw = point(length, cut, pos, -side if reverse else side)
            for j, value in enumerate(raw):
                total[j] += weight*value
            if redundant is not None:
                reaction = weight*point(length, redundant, pos)[3] / unit_middle
                for j, effect in enumerate(correction):
                    total[j] -= reaction*effect
                total[-1] += reaction
        return total
    return response


class Comparisons:
    def __init__(self):
        self.n = 0
        self.max_abs = 0.0

    def check(self, actual, expected):
        x = np.asarray(actual, dtype=float)
        y = np.asarray(expected, dtype=float)
        if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
            raise AssertionError("invalid shape or nonfinite study result")
        np.testing.assert_allclose(x, y, atol=ATOL, rtol=RTOL)
        self.max_abs = max(self.max_abs, float(np.max(np.abs(x-y), initial=0.0)))
        self.n += int(x.size)


def crossing(length, cut, support, reverse, train):
    structure = model(length, support)
    bars = list(range(len(structure["members"])))
    if reverse:
        bars.reverse()
    job = dict(operation="moving", model=structure, load=load(),
               path=[dict(bar=i, reverse=reverse) for i in bars],
               axles=[dict(offset=d, weight=w) for d, w in train],
               probes=probes(cut, support))
    actual = call(job)
    reference = analytical(length, cut, support, reverse, train)
    known_knots = [0, length, cut] + ([] if support is None else [support])
    events = sorted({(length-x if reverse else x)+d for d, _ in train for x in known_knots})
    check = Comparisons()
    check.check(actual["events"], events)
    tracks = actual["tracks"]
    check.check(np.transpose([t["values"] for t in tracks]), [reference(x) for x in events])
    candidates = [reference(x) for x in events]
    area = np.zeros(len(tracks))
    nodes, weights = np.polynomial.legendre.leggauss(5)
    for i, (lo, hi) in enumerate(zip(events, events[1:])):
        candidates.extend([reference(lo, 1), reference(hi, -1)])
        for t in (0.011, 0.18, 0.34, 0.48, 0.57, 0.71, 0.91, 0.993):
            x = lo + t*(hi-lo)
            p = 2*t - 1
            row = []
            for track in tracks:
                seg = track["pieces"][i]
                row.append(seg["c0"] + p*(seg["c1"] + p*(seg["c2"] + p*seg["c3"])))
            check.check(row, reference(x))
        for node, w in zip(nodes, weights):
            area += (hi-lo)/2 * w * np.asarray(reference(lo + (hi-lo)*(1+node)/2))
    check.check([t["integral"] for t in tracks], area)
    for j, track in enumerate(tracks):
        for field, sign in (("minimum", 1), ("maximum", -1)):
            # Equilibrium forces are linear or cubic in contact position.
            # Independent scalar optimization recovers interior peaks without
            # using the reported critical positions as search starts.
            best = min(sign*y[j] for y in candidates)
            for lo, hi in zip(events, events[1:]):
                for part in range(3):
                    bounds = (lo + (hi-lo)*part/3, lo + (hi-lo)*(part+1)/3)
                    value = minimize_scalar(lambda x: sign*reference(x)[j], method="bounded",
                                            bounds=bounds, options={"xatol": 1e-13}).fun
                    best = min(best, value)
            peak = track[field]
            check.check(peak["value"], sign*best)
            side = {"before": -1, "at": 0, "after": 1}[peak["side"]]
            check.check(peak["value"], reference(peak["position"], side)[j])
    # A deliberately simple fixed grid is compared only to illustrate
    # why an event-aware analysis matters for this particular input.
    fixed_grid = [reference(x)[1] for x in np.arange(0., events[-1], 0.25)]
    peak_moment = tracks[1]["maximum"]
    return dict(length=length, cut=cut, intermediate_support=support, reverse=reverse,
                offset_weight=train, events=len(events), comparisons=check.n, max_abs_error=check.max_abs,
                moment_maximum=peak_moment, moment_maximum_sampled_every_0_25=max(fixed_grid),
                deflection_minimum=tracks[3]["minimum"], shear_maximum=tracks[2]["maximum"])


def combinations():
    length, cut, level = 9.0, 3.75, 0.125
    cases = [dict(name="A", load=load([(2.0, 12.0)])), dict(name="B", load=load([(7.0, 5.5)]))]
    factors = [(0.5, 1.0), (1.25, -2.0), (-3.0, 0.0), (0.0, 0.0)]
    rows = [dict(name=f"C{i}", factors=[dict(source="A", scale=x), dict(source="B", scale=y)])
            for i, (x, y) in enumerate(factors)]
    job = dict(operation="envelope", model=model(length, level=level), cases=cases,
               probes=probes(cut, None), combinations=rows)
    output = call(job)
    expected = np.asarray([12*x*np.array(point(length, cut, 2.0)) + 5.5*y*np.array(point(length, cut, 7.0))
                           for x, y in factors])
    expected[:, 3] += level
    check = Comparisons()
    check.check(output["values"], expected)
    for key, func in (("minima", np.argmin), ("maxima", np.argmax)):
        indices = func(expected, axis=0)
        if [v["name"] for v in output[key]] != [rows[i]["name"] for i in indices]:
            raise AssertionError(f"{key} governing row labels differ")
    call({**job, "combinations": [dict(name="missing", factors=[dict(source="Z", scale=1)])]}, reject=True)
    return dict(rows=len(rows), support_translation=level, comparisons=check.n,
                max_abs_error=check.max_abs, governing_labels_checked=True, unknown_source_rejected=True)


def distributed():
    # Direct integration over the physical loaded length using the Green
    # function, independent of SpanLab's edge differentiation and integration.
    blocks = [dict(offset=0., extent=2.4, intensity=5.5),
              dict(offset=3.2, extent=2., intensity=6.1)]
    path = [dict(bar=i, reverse=True) for i in [1, 0]]
    job = dict(operation="sweep", model=model(16., 6.), path=path,
               probes=probes(7.875, 6.), blocks=blocks)
    response = call(job)
    line = analytical(16., 7.875, 6., True, [(0., 1.)])
    nodes, weights = np.polynomial.legendre.leggauss(5)

    def observations(x):
        val = np.zeros(6)
        for b in blocks:
            stop = x-b["offset"]
            for left, right in [(0., 8.125), (8.125, 10.), (10., 16.)]:
                a, z = max(left, stop-b["extent"]), min(right, stop)
                if a < z:
                    for t, w in zip(nodes, weights):
                        y = line((a+z)/2+(z-a)*t/2)
                        val += np.array(y)*(w*(z-a)*b["intensity"]/2)
        return val

    check = Comparisons()
    marks = sorted({x+edge for x in (0., 8.125, 10., 16.) for b in blocks
                    for edge in (b["offset"], b["offset"]+b["extent"])})
    check.check(response["events"], marks)
    for i, tr in enumerate(response["tracks"]):
        check.check(tr["closure"], 0.)
        for piece in tr["pieces"]:
            r = piece["slope"]
            for t in [-1., -.45, 0., .71, 1.]:
                d = (r["x1"]-r["x0"])/2
                y = piece["initial"] + d*sum(r[f"c{k}"]*(t**(k+1)-(-1)**(k+1))/(k+1) for k in range(4))
                check.check(y, observations(r["x0"]+d*(1+t))[i])
        for name, sign in [("minimum", 1), ("maximum", -1)]:
            p = tr[name]
            check.check(p["value"], observations(p["position"])[i])
            values = [sign*observations(x)[i] for x in marks]
            for a, b in zip(marks, marks[1:]):
                result = minimize_scalar(lambda x: sign*observations(x)[i], bounds=(a,b),
                                         method="bounded", options={"xatol":1e-11})
                values.append(result.fun)
            check.check(sign*p["value"], min(values))
    return dict(comparisons=check.n, max_abs_error=check.max_abs,
                events=len(marks), maximum_moment=response["tracks"][1]["maximum"])


def run():
    passages = [crossing(10.0, 4.3127, None, False, [(0.0, 3.5), (0.00037, 8.0)]),
                crossing(8.0, 2.0, None, True, [(0.0, 1.0)]),
                crossing(16.0, 7.875, 6.0, True, [(0.0, 10.0), (2.25, 7.5), (5.125, 6.0)]),
                crossing(16.0, 3.625, 6.0, False, [(0.0, 10.0), (18.0, 7.5)])]
    if passages[0]["moment_maximum"]["value"] <= passages[0]["moment_maximum_sampled_every_0_25"]:
        raise AssertionError("narrow-tandem peak was not recovered")
    if not math.isclose(passages[1]["deflection_minimum"]["position"], math.sqrt(20), abs_tol=2e-9):
        raise AssertionError("off-cut stationary point lost")
    static = combinations()
    patches = distributed()
    return {"pass": True, "backend": "MoonBit release JS via node tools/run.mjs",
            "reference": "pin-roller Green function, force-method redundant, SciPy scalar optimization, Gauss integration",
            "scipy": scipy.__version__, "numpy": np.__version__, "atol": ATOL, "rtol": RTOL,
            "distributed": patches,
            "scalar_comparisons": sum(p["comparisons"] for p in passages) + static["comparisons"] + patches["comparisons"],
            "passages": passages, "combinations": static}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--report", type=Path)
    options = cli.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False)
    if options.report:
        options.report.write_text(result + "\n", encoding="utf8", newline="\n")
    print(result)
