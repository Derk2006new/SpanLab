"""Check the public MoonBit CLI through independent finite-element quadrature and SciPy."""
import argparse
import json
from pathlib import Path
import subprocess
import shutil

import numpy as np
import scipy
from scipy.linalg import eigh, solve, lu_factor, lu_solve
from scipy.signal import lsim

ROOT = Path(__file__).resolve().parents[1]


def invoke(job, reject=False):
    process = subprocess.run(
        [shutil.which("node") or "node", "tools/run.mjs"], cwd=ROOT, input=json.dumps(job, allow_nan=False),
        capture_output=True, encoding="utf-8", timeout=50,
    )
    if reject:
        if process.returncode == 0 or not process.stderr.strip():
            raise AssertionError("expected explicit rejection of invalid dynamic input")
        return None
    if process.returncode:
        raise RuntimeError(process.stderr)
    return json.loads(process.stdout)


def portal():
    # Deliberately non-orthogonal. The rafter's right end has its own rotation.
    def bar(a, b, area, inertia, density, release=False, truss=False):
        return dict(a=a, b=b, e=27_000_000.0, area=area, inertia=inertia,
                    density=density, release_a=False, release_b=release, truss=truss)

    return dict(
        nodes=[dict(x=x, y=y) for x, y in [(0, 0), (.7, 2.8), (3.8, 3.4), (4.1, 0)]],
        members=[bar(0, 1, .014, .00036, 820),
                 bar(1, 2, .022, .0004, 710, release=True),
                 bar(2, 3, .016, .00041, 810),
                 bar(1, 3, .005, 0, 650, truss=True)],
        supports=[dict(dof=d, value=0) for d in (0, 1, 2, 9, 10, 11)],
        springs=[dict(dof=3, k=2400), dict(dof=7, k=1800)],
    )


def integrate(model, nodal):
    # Direct integration over shape functions. Unlike the production code
    # there is no precomputed beam mass, stiffness or rotated 6x6 matrix.
    hinge_ids = [2*i + j for i, bar in enumerate(model["members"])
                 for j, key in enumerate(("release_a", "release_b")) if bar[key]]
    n = len(nodal) + len(hinge_ids)
    mass = np.diag(np.r_[nodal, np.zeros(len(hinge_ids))])
    stiffness = np.zeros((n, n))
    for spring in model["springs"]:
        d = spring["dof"]
        stiffness[d, d] += spring["k"]
    axes = np.array([(p["x"], p["y"]) for p in model["nodes"]], dtype=float)
    xx, ww = np.polynomial.legendre.leggauss(6)
    for i, bar in enumerate(model["members"]):
        a, b = bar["a"], bar["b"]
        dx = axes[b] - axes[a]
        length = np.linalg.norm(dx)
        tangent = dx / length
        normal = np.array([-tangent[1], tangent[0]])
        extent = [slice(3*j, 3*j + 2) for j in (a, b)]
        rot = [len(nodal) + hinge_ids.index(2*i+j) if 2*i+j in hinge_ids else 3*node+2
               for j, node in enumerate((a, b))]
        for t, weight in zip((xx + 1)/2, ww * length/2, strict=True):
            axial, lateral, strain, curvature = np.zeros((4, n))
            axial[extent[0]] = (1-t)*tangent
            axial[extent[1]] = t*tangent
            strain[extent[0]] = -tangent/length
            strain[extent[1]] = tangent/length
            if bar["truss"]:
                lateral[extent[0]] = (1-t)*normal
                lateral[extent[1]] = t*normal
            else:
                lateral[extent[0]] = (1-t)**2 * (1+2*t)*normal
                lateral[extent[1]] = t*t*(3-2*t)*normal
                lateral[rot] = [length*t*(1-t)**2, -length*t*t*(1-t)]
                curvature[extent[0]] = (12*t-6)*normal/length**2
                curvature[extent[1]] = -curvature[extent[0]]
                curvature[rot] = [(6*t-4)/length, (6*t-2)/length]
            displacement = np.stack([axial, lateral])
            mass += weight * bar["density"] * bar["area"] * displacement.T @ displacement
            stiffness += weight * bar["e"] * (bar["area"]*np.outer(strain, strain)
                                              + bar["inertia"]*np.outer(curvature, curvature))
    return mass, stiffness, hinge_ids


def run():
    evidence = {}

    def check(name, got, expected, atol=1e-9, rtol=5e-8):
        actual = np.asarray(got, dtype=float)
        ref = np.asarray(expected, dtype=float)
        if actual.shape != ref.shape or not np.all(np.isfinite(actual)):
            raise AssertionError(name + ": non-finite value or shape mismatch")
        np.testing.assert_allclose(actual, ref, atol=atol, rtol=rtol, err_msg=name)
        rec = evidence.setdefault(name, dict(compared=0, max_abs=0.0, atol=atol, rtol=rtol))
        rec["compared"] += actual.size
        rec["max_abs"] = max(rec["max_abs"], float(np.max(np.abs(actual-ref))))

    model = portal()
    nodal = [0.0, 0.0, 0.0, 1.3, 1.7, .02, 2.0, 1.9, .03, 0.0, 0.0, 0.0]
    mass, stiffness, hinges = integrate(model, nodal)
    base = dict(model=model, nodal_mass=nodal)
    free = np.array([3, 4, 5, 6, 7, 8, 12])
    n = len(free)
    rigid = np.zeros((len(mass), 2))
    rigid[0:len(nodal):3, 0] = 1
    rigid[1:len(nodal):3, 1] = 1
    coupling = mass[free] @ rigid
    m, k = (matrix[np.ix_(free, free)] for matrix in (mass, stiffness))
    expected, modes = eigh(k, m)
    result = invoke(dict(**base, operation="modes", count=20))
    assert result["dimension"] == n and result["hinge_ends"] == hinges
    check("rigid translation mass", [result["mass_x"], result["mass_y"]], np.diag(rigid.T @ mass @ rigid))
    check("frequencies Hz", [row["frequency_hz"] for row in result["modes"]], np.sqrt(expected)/(2*np.pi))
    for j, row in enumerate(result["modes"]):
        expanded = np.zeros(len(mass))
        expanded[free] = modes[:,j]
        supplied = np.r_[row["shape"], row["hinge_rotations"]]
        if np.dot(expanded, supplied) < 0:
            expanded *= -1
        check("mass-normalized mode shapes", supplied, expanded)
        check("participating mass", [row["effective_x"], row["effective_y"]], (modes[:,j] @ coupling)**2)
        if row["residual"] > 1e-8:
            raise AssertionError("excessive modal residual")

    freq = [0, .8, 3.5, 7.0, 15.0, 30.0, 70.0, 200.0]
    probes = [3, 4, 5, 6, 7, 8]
    loads = [dict(dof=3, value=5.0), dict(dof=7, value=-7.0), dict(dof=5, value=.75)]
    alpha, beta = .18, .00065
    damping = alpha*m + beta*k
    sweep = dict(frequencies_hz=freq, loads=loads, alpha=alpha, beta=beta, probes=probes)
    response = invoke(dict(**base, operation="harmonic", input=sweep))
    spatial = np.zeros(n)
    for load in loads:
        spatial[free == load["dof"]] += load["value"]
    for f, row in zip(freq, response, strict=True):
        w = 2*np.pi*f
        solution = solve(k - w*w*m + 1j*w*damping, spatial)[:len(probes)]
        check("phasor real", row["real"], solution.real, atol=2e-12)
        check("phasor imaginary", row["imag"], solution.imag, atol=2e-12)
        check("phasor magnitude", row["amplitudes"], np.abs(solution), atol=2e-12)

    # Cast the second-order equations into an independent first-order
    # descriptor system. Crank-Nicolson on that system should coincide
    # with acceleration-form Newmark for these linear problems.
    dt = .0025
    t = dt*np.arange(241)
    gx, gy = .12*np.sin(19*t), .08*np.cos(22*t + .3)
    x, y = 11*np.cos(5*t), 3*np.sin(25*t + .5)
    forcing = -np.stack([gx, gy], axis=1) @ coupling.T
    forcing[:,0] += x
    forcing[:,4] += y
    history = dict(dt=dt, alpha=alpha, beta=beta, base_x=gx.tolist(), base_y=gy.tolist(),
                   loads=[dict(dof=3, values=x.tolist()), dict(dof=7, values=y.tolist())],
                   probes=probes)
    response = invoke(dict(**base, operation="history", input=history))
    q = np.zeros((len(t), 2*n))
    zeros, ident = np.zeros_like(m), np.eye(n)
    left = np.block([[ident, zeros], [zeros, m]])
    op = np.block([[zeros, ident], [-k, -damping]])
    solver = lu_factor(left - .5*dt*op)
    for j in range(1,len(t)):
        source = np.r_[np.zeros(n), .5*dt*(forcing[j-1] + forcing[j])]
        q[j] = lu_solve(solver, (left + .5*dt*op) @ q[j-1] + source)
    u, v = np.split(q, 2, axis=1)
    acceleration = solve(m, (forcing-u@k.T-v@damping.T).T).T
    check("time", response["time"], t)
    for i, trace in enumerate(response["traces"]):
        check("Newmark displacement", trace["displacement"], u[:, i], atol=1e-12)
        check("Newmark velocity", trace["velocity"], v[:, i], atol=1e-11)
        check("Newmark acceleration", trace["acceleration"], acceleration[:, i])
        ground = (gx, gy, 0.0)[probes[i] % 3]
        check("absolute acceleration", trace["absolute_acceleration"], acceleration[:, i] + ground)
    check("strain energy", response["elastic"], .5*np.sum(u*(u@k),axis=1), atol=1e-11)
    check("kinetic energy", response["kinetic"], .5*np.sum(v*(v@m),axis=1), atol=1e-11)
    increment = np.diff(u,axis=0)
    paired_work = np.sum(.5*(forcing[:-1]+forcing[1:])*increment,axis=1)
    dissipation = np.sum(.5*(v[:-1]+v[1:])@damping*increment,axis=1)
    check("input work", response["work"], np.r_[0, paired_work.cumsum()], atol=1e-11)
    check("dissipation", response["dissipated"], np.r_[0, dissipation.cumsum()], atol=1e-11)
    if response["max_balance_error"] > 1e-10:
        raise AssertionError("Newmark energy audit failed")

    # Every input segment is a linear ramp in scipy.signal.lsim.
    periods = [0, .04, .075, .16, .5, 1.6]
    ratios = [0, .02, .35, 1, 1.5]
    step, subdivisions = .015, 4
    knots = step*np.arange(126)
    signal = np.sin(31*knots + .1)*np.exp(-knots) + .18*np.cos(85*knots)
    times = np.linspace(0, knots[-1], (len(knots)-1)*subdivisions+1)
    upsampled = np.interp(times, knots, signal)
    for zeta in ratios:
        job = dict(dt=step, acceleration=signal.tolist(), damping=zeta,
                   periods=periods,subdivisions=subdivisions)
        rows = invoke(dict(operation="spectrum", input=job))
        for period, row in zip(periods, rows, strict=True):
            if period == 0:
                check("rigid peak", row["absolute_acceleration"], np.abs(signal).max())
                continue
            w = 2*np.pi/period
            state = (np.array([[0,1],[-w*w,-2*zeta*w]]), np.array([[0],[-1]]),
                     np.eye(2), np.zeros((2,1)))
            _, trajectory, _ = lsim(state, upsampled, times, interp=True)
            displacement, velocity = trajectory.T
            absolute = -w*w*displacement-2*zeta*w*velocity
            for key, values, name in (("displacement",displacement,"displacement_time"),
                                      ("velocity",velocity,"velocity_time"),
                                      ("absolute_acceleration",absolute,"acceleration_time")):
                peak = np.argmax(abs(values))
                check("spectrum "+key, row[key], abs(values[peak]), atol=1e-11)
                check("spectrum peak times", row[name], times[peak], atol=1e-11)
            check("pseudo velocity", row["pseudo_velocity"], w*abs(displacement).max())
            check("pseudo acceleration", row["pseudo_acceleration"], w*w*abs(displacement).max())
    invoke(dict(**base, operation="history",input={**history,"base_y":[0,0]}), reject=True)
    invoke(dict(**base, operation="harmonic",input={**sweep,"frequencies_hz":[-1]}), reject=True)
    invoke(dict(operation="spectrum", input={**job,"periods":[.001]}), reject=True)
    return {
        "pass": True,
        "backend": "MoonBit release JS via tools/run.mjs",
        "numpy": np.__version__, "scipy": scipy.__version__,
        "source": "deterministic inclined portal with released rafter, truss, nodal inertia, distributed mass and two springs",
        "reference": ["6-point Gauss quadrature on Hermite basis functions", "scipy.linalg.eigh",
                      "complex dynamic stiffness solve", "first-order descriptor Crank-Nicolson",
                      "scipy.signal.lsim with first-order hold"],
        "modes": n, "harmonic_frequencies_hz": freq, "history_steps_including_t0": len(t),
        "oscillator_damping_ratios": ratios, "oscillator_periods": periods,
        "rejected": ["mismatched time series", "negative cyclic frequency", "undersampled spectrum"],
        "scalar_comparisons":sum(field["compared"] for field in evidence.values()),
        "fields": evidence,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False)
    if args.report:
        args.report.write_text(result+"\n", encoding="utf8",newline="\n")
    print(result)
