"""Moving force on a simply supported Euler-Bernoulli beam.

Use a continuum sine basis and closed-form integration of each sinusoid.
No Hermite functions, FE stiffness or discrete mode shapes enter this side.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
L, EI, MU = 20., 1e8, 392.5
OMEGA=np.pi**2/L**2*np.sqrt(EI/MU)


def run_job(job):
    r=subprocess.run([shutil.which("node") or "node","tools/run.mjs"],cwd=ROOT,encoding="utf8",
                     input=json.dumps(job),capture_output=True,timeout=70)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return json.loads(r.stdout)


def integral(z, a, active):
    # Finite limit for coincident exponents, including undamped resonance.
    if abs(a-z) < 1e-12:
        return active*np.exp(z*active)
    return (np.exp(a*active)-np.exp(z*active))/(a-z)


def reference(job,t,location,reverse):
    speed=job["input"]["speed"]
    damping=job["input"]["damping"]
    u=np.zeros_like(t)
    v=np.zeros_like(t)
    static=np.zeros_like(t)
    for axle in job["axles"]:
        elapsed=t-axle["offset"]/speed
        active=np.clip(elapsed,0,L/speed)
        x=active*speed
        if reverse:
            x=L-x
        a,b=np.minimum(x,location),L-np.maximum(x,location)
        static-=axle["weight"]*a*b*(L*L-a*a-b*b)/(6*L*EI)
        for j in range(1,job["count"]+1):
            w=j*j*OMEGA
            z=w*complex(-damping,np.sqrt(1-damping*damping))
            frequency=1j*np.pi*j*speed/L
            convolution=(integral(z,frequency,active)-integral(z,-frequency,active))/(2j)
            convolution*=np.exp(z*np.maximum(0,elapsed-L/speed))
            amplitude=-2*axle["weight"]/(MU*L)*np.sin(j*np.pi*location/L)
            amplitude*=(-1)**(j+1) if reverse else 1
            u+=amplitude*convolution.imag/z.imag
            v+=amplitude*(convolution.real+z.real*convolution.imag/z.imag)
    return u,v,static


def trial(name,n,count,speed,damping,reverse=False):
    job=json.loads((ROOT/"examples/crossing.json").read_text(encoding="utf8"))
    m=job["model"]
    template=m["members"][1]
    m["nodes"]=[dict(x=i*L/n,y=0.) for i in range(n+1)]
    m["members"]=[dict(template,a=i,b=i+1,release_a=i==0,release_b=i==n-1) for i in range(n)]
    m["supports"][-1]["dof"]=3*n+1
    job["path"]=[dict(bar=i,reverse=reverse) for i in (reversed(range(n)) if reverse else range(n))]
    job["input"].update(speed=speed,damping=damping,tail=.25)
    job["count"]=count
    job["dofs"]=[3*(n//4)+1,3*(n//2)+1]
    if reverse:
        job["axles"].extend([dict(offset=2.65,weight=6250.),dict(offset=6.,weight=8000.)])
    actual=run_job(job)
    t=np.array(actual["time"])
    stat=dict(name=name,elements=n,modes=count,speed=speed,samples=len(t),probes=[],comparisons=0)
    for i,x in enumerate([L/4,L/2]):
        expected=reference(job,t,x,reverse)
        result={}
        for field,y in zip(["displacement","velocity","quasi_static"],expected):
            measured=np.array(actual["traces"][i][field])
            if not np.isfinite(measured).all() or not np.isfinite(y).all():
                raise AssertionError(field)
            normalized=float(np.max(abs(measured-y))/np.max(abs(y)))
            limit=2e-8 if field=="quasi_static" else 2e-4
            if normalized>limit:
                raise AssertionError((name,x,field,normalized))
            stat["comparisons"]+=len(t)
            result[field]=normalized
        stat["probes"].append(dict(x=x,max_abs_error_divided_by_reference_peak=result))
    return stat


def check():
    cases=[trial("constant speed",32,4,40.,.02),
           trial("undamped first-mode resonance",32,1,OMEGA*L/np.pi,0.),
           trial("reverse three-axle passage",32,4,32.,.03,True)]
    return {"pass":True,"reference":"simply supported beam, continuum sine basis, analytic Duhamel integral",
            "relative_to_channel_peak_limits":{"quasi_static":2e-8,"displacement":2e-4,"velocity":2e-4},
            "scalar_comparisons":sum(x["comparisons"] for x in cases),"cases":cases}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    data=json.dumps(check(),indent=2,allow_nan=False)
    if args.report:
        args.report.write_text(data+"\n",encoding="utf8",newline="\n")
    print(data)
