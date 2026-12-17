"""Independent checks of the actual JS release, through its stdin interface."""
import argparse
import json
import tempfile
import subprocess
import shutil
from pathlib import Path
from importlib.metadata import version

from anastruct import SystemElements
import gmsh
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
COUNTS = {}


def sample(name):
    return json.loads((ROOT / "examples" / (name + ".json")).read_text(encoding="utf8"))


def solve(job):
    res = subprocess.run([shutil.which("node") or "node", "tools/run.mjs"], cwd=ROOT, input=json.dumps(job),
                         encoding="utf8", capture_output=True)
    if res.returncode:
        raise RuntimeError(res.stderr)
    return json.loads(res.stdout)


def check(label, actual, expected, atol=1e-9, rtol=1e-8):
    a, b = np.asarray(actual, float), np.asarray(expected, float)
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError((label, a.shape, b.shape))
    np.testing.assert_allclose(a, b, atol=atol, rtol=rtol, err_msg=label)
    stats = COUNTS.setdefault(label, dict(count=0, max_abs_error=0., atol=atol, rtol=rtol))
    stats["count"] += a.size
    stats["max_abs_error"] = max(stats["max_abs_error"], float(abs(a - b).max()))


def anastruct_reference():
    rng = np.random.default_rng(40116)
    # Use exactly representable lengths (including 3-4-5 triangles)
    # to isolate the solver from the reference's float32 geometry.
    for i in range(36):
        points = [[0, 0], [0, 4], [3, 6.25], [6, 4], [6, 0]] if i % 2 else [
            [0, 0], [2, 1.5], [4, 1.5], [6, 3]]
        rounded = i >= 24
        if rounded:
            points = [[0, 0], [0, 4], [3, 5], [7, 4], [7, 0]]
        system = SystemElements()
        model = dict(nodes=[dict(x=x, y=y) for x, y in points], members=[], supports=[], springs=[])
        load = dict(points=[], lines=[], strains=[], nodal=[])
        for j, xy in enumerate(points[1:]):
            m = dict(sample("cantilever")["model"]["members"][0], a=j, b=j+1,
                     area=rng.uniform(.004, .015), inertia=rng.uniform(.00004, .0002))
            model["members"].append(m)
            system.add_element([points[j], xy], EA=m["e"]*m["area"], EI=m["e"]*m["inertia"])
        fixed = [0, len(points)-1] if i % 2 or rounded else [0]
        for n in fixed:
            system.add_support_fixed(n+1)
            model["supports"] += [dict(dof=3*n+k, value=0) for k in range(3)]
        for n in range(1, len(points) - (len(fixed)-1)):
            fx, fy = rng.uniform(-10000, 10000, 2)
            system.point_load(n+1, Fx=fx, Fy=fy)
            load["nodal"] += [dict(dof=3*n, value=fx), dict(dof=3*n+1, value=fy)]
        system.solve()
        actual = solve(dict(model=model, load=load, operation="diagram"))
        solution = actual["solution"]
        # anaStruct reports clockwise phi and the actions on the supports.
        reference = [[r["ux"], r["uy"], -r["phi_z"]] for r in system.get_node_displacements()]
        # For irrational member lengths normalize each component by its peak.
        if rounded:
            displacement = np.asarray(solution["displacements"]).reshape(-1,3)
            scale = np.max(np.abs(reference),axis=0)
            check("oblique roof displacement / component peak",displacement/scale,
                  np.asarray(reference)/scale,2e-6,0.)
        else:
            check("anaStruct displacements", solution["displacements"], np.ravel(reference), 1e-11)
        reactions = system.get_node_results_system()
        for n in fixed:
            ref = [-reactions[n][key] for key in ("Fx", "Fy", "Tz")]
            if rounded:
                check("oblique roof reactions", solution["reactions"][3*n:3*n+3], ref, .002, 2e-6)
            else:
                check("anaStruct reactions", solution["reactions"][3*n:3*n+3], ref, 2e-6)
        check("static work residual", actual["energy"]["relative_defect"], 0., 1e-9)


def opensees():
    # Published OpenSees Basic Truss Example, section 4.1.1, converted to SI.
    r = solve(sample("opensees"))
    check("OpenSees tip in", np.array(r["solution"]["displacements"][9:11])/.0254,
          [.5300927771322838, -.1778936384693177], 1e-12, 1e-12)
    check("OpenSees axial kip", [d["values"][0]["axial"]/4448.2216152605 for d in r["diagrams"]],
          [43.9352, -57.5463, -55.3114], 5.01e-5, 0.)


def mesh_reference(write_example):
    gmsh.initialize([], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        with tempfile.TemporaryDirectory(dir=ROOT / "_build") as folder:
            source, result = [Path(folder) / f for f in ["input.msh", "out.msh"]]
            gmsh.model.add("test")
            geo = gmsh.model.geo
            a, b = geo.addPoint(0, 0, 0), geo.addPoint(4, 0, 0)
            edge = geo.addLine(a, b)
            geo.synchronize()
            for dim, entity, tag, label in [(1, edge, 10, "Beam group"), (0, a, 20, "Clamp"), (0, b, 30, "Tip")]:
                gmsh.model.addPhysicalGroup(dim, [entity], tag)
                gmsh.model.setPhysicalName(dim, tag, label)
            gmsh.model.mesh.setTransfiniteCurve(edge, 9)
            gmsh.model.mesh.generate(1)
            gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
            gmsh.option.setNumber("Mesh.Binary", 0)
            gmsh.write(str(source))
            job = dict(operation="mesh", mesh=source.read_text(encoding="utf8"),
                       properties=[dict(group=10, e=2e11, area=.01, inertia=.0001, density=7800, truss=False)],
                       restraints=[dict(group=20, dx=True, dy=True, rz=True)],
                       point_forces=[dict(group=30, fx=0, fy=-1000)])
            response = solve(job)
            result.write_text(response["result_msh"], encoding="utf8", newline="\n")
            gmsh.clear()
            gmsh.open(str(result))
            seen = set()
            for tag in gmsh.view.getTags():
                name = gmsh.view.option.getString(tag, "Name")
                kind, labels, values, _, width = gmsh.view.getModelData(tag, 0)
                seen.add(name)
                if kind == "ElementData":
                    if len(labels) != 8 or width != 1:
                        raise AssertionError(name)
                    _, ids, links = gmsh.model.mesh.getElements(1)
                    element_map = dict(zip(ids[0], links[0].reshape(-1, 2)))
                    for el, val in zip(labels, values):
                        start, end = element_map[el]
                        x = gmsh.model.mesh.getNode(start if name.endswith("A") else end)[0][0]
                        sign = 1 if name.endswith("A") else -1
                        expected = sign * (1000*(4-x) if " M " in name else 1000 if "Fy" in name else 0)
                        check("Gmsh member results", val[0], expected, 2e-6)
                elif kind == "NodeData" and len(labels) == 9:
                    for node, val in zip(labels, values):
                        x = gmsh.model.mesh.getNode(node)[0][0]
                        y = -1000*x*x*(12-x)/(6*2e7)
                        rz = -1000*x*(8-x)/(2*2e7)
                        ref = {"Displacement": [0,y,0], "Rotation":[rz],
                               "Reaction":[0,1000 if x==0 else 0,0],
                               "Reaction moment":[4000 if x==0 else 0]}[name]
                        check("Gmsh " + name, val, ref, 1e-10 if name in ("Rotation","Displacement") else 2e-6)
                else:
                    raise AssertionError(name)
            if len(seen) != 10:
                raise AssertionError(seen)
            if write_example:
                (ROOT/"examples/mesh.json").write_text(json.dumps(job, indent=2)+"\n", encoding="utf8", newline="\n")
            return sorted(seen)
    finally:
        gmsh.finalize()


def inverse_reference():
    job = sample("identify")
    observations = np.array([[r["value"], r["sigma"]] for r in job["readings"]])
    # Cantilever displacement at x due to a unit load at a, using reciprocity.
    def v(x, a):
        d = min(x, a)
        return -1000*d**2*(3*max(x, a)-d)/(6*2e7)
    matrix = np.array([[1000,1000*a,v(4,a),-1000*a*a/(2*2e7)] for a in [2,4]]).T
    targets = np.array([[v(2,2),v(2,4)],[0,-1000]])
    b, sigma = observations.T
    A, y = matrix / sigma[:,None], b/sigma
    pinv = np.linalg.pinv(A)
    estimate, covariance = pinv@y, pinv@pinv.T
    actual = solve(job)
    fit = actual["fit"]
    check("NumPy SVD scales", [e["scale"] for e in fit["estimates"]], estimate)
    check("NumPy SVD covariance", fit["covariance"], covariance, 1e-13)
    check("NumPy forecast covariance", actual["covariance"], targets@covariance@targets.T, 1e-13)
    check("unobserved responses", actual["mean"], targets@estimate)
    for i, diag in enumerate(fit["sensors"]):
        use = np.arange(4) != i
        alt = np.linalg.lstsq(A[use], y[use], rcond=None)[0]
        check("four separate leave-one-out fits", diag["deleted_prediction"], matrix[i]@alt)


def sections_and_modes():
    props = solve(sample("box"))
    check("hollow rectangle", [props[k] for k in ("area","ixx","iyy","cx","cy")],
          [.24*.4-.216*.36, (.24*.4**3-.216*.36**3)/12, (.4*.24**3-.36*.216**3)/12, .12, .2], 1e-13)
    stages = solve(sample("convergence"))
    beta = np.array([1.875104068711961,4.694091132974174])
    exact = beta**2*np.sqrt(2e7/(7850*.01))/(2*np.pi*4**2)
    check("cantilever continuum Hz", stages[-1]["frequencies"], exact, 1e-8, 6e-6)
    return dict(continuum_hz=exact.tolist(), coarse=stages[0]["frequencies"], fine=stages[-1]["frequencies"])


def run(write_example):
    views = mesh_reference(write_example)
    opensees()
    inverse_reference()
    freqs = sections_and_modes()
    anastruct_reference()
    return {"pass":True, "versions":{n:version(n) for n in ("anastruct","gmsh","numpy")},
            "frames":36, "gmsh_views":views, "convergence":freqs, "comparisons":COUNTS,
            "scalar_comparisons":sum(c["count"] for c in COUNTS.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--report", type=Path)
    parser.add_argument("--write-example", action="store_true")
    args = parser.parse_args()
    answer = json.dumps(run(args.write_example),indent=2,allow_nan=False)
    if args.report:
        args.report.write_text(answer+"\n",encoding="utf8",newline="\n")
    print(answer)
