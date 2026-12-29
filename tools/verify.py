"""Rebuild, consume the packaged library and run independent validation."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

from source_count import ROOT, count

TARGETS = ("wasm", "wasm-gc", "js")
OUT = ROOT / "_build/validation"
MOON = shutil.which("moon") or "moon"
NODE = shutil.which("node") or "node"


def run(args,cwd=ROOT):
    env = {**os.environ,"PYTHONUTF8":"1"}
    r=subprocess.run(args,cwd=cwd,encoding="utf8",errors="replace",capture_output=True,env=env,timeout=360)
    log = r.stdout + r.stderr
    if r.returncode:
        raise RuntimeError(" ".join(map(str,args))+"\n"+log[-5000:])
    return log


def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)


def tests(output):
    hit=re.search(r"Total tests: (\d+), passed: (\d+), failed: (\d+)",output)
    require(hit and hit[1]==hit[2] and int(hit[1])>0 and not int(hit[3]),output[-1200:])
    return int(hit[1])


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def consumer(path):
    with tempfile.TemporaryDirectory(prefix="spanlab-consumer-",dir=ROOT.parent) as name:
        work=Path(name)
        lib, app=work/"library", work/"client"
        app.mkdir()
        with zipfile.ZipFile(path) as z:
            require(z.testzip() is None,"bad archive CRC")
            names=z.namelist()
            require(len(set(names))==len(names),"duplicate paths in module ZIP")
            for filename in names:
                p=PurePosixPath(filename)
                require(not p.is_absolute() and ".." not in p.parts and "\\" not in filename and ":" not in filename,
                        "unsafe package path")
                require(not set(p.parts)&{".git","_build","_work",".venv","__pycache__","SpanLab.html"},
                        "build cache leaked into package")
            for f in ["moon.mod","README.md","LICENSE","tools/consumer.mbt.txt","api/moon.pkg"]:
                require(f in names,f+" not found in moon package")
            z.extractall(lib)
        mod=(lib/"moon.mod").read_text(encoding="utf8")
        module=re.search(r'^name\s*=\s*"([^"]+)"',mod,re.M)[1]
        version=re.search(r'^version\s*=\s*"([^"]+)"',mod,re.M)[1]
        (work/"moon.work").write_text('members = ["./library","./client"]\n',encoding="utf8")
        client="checks/spanlab_consumer"
        (app/"moon.mod").write_text(f'name = "{client}"\nversion = "0.1.0"\nimport {{ "{module}@{version}", }}\n',encoding="utf8")
        packages=sorted(x.name for x in lib.iterdir() if (x/"moon.pkg").exists() and x.name!="api")
        imports="".join(f'  "{module}/{pkg}",\n' for pkg in packages)
        (app/"moon.pkg").write_text('import {\n'+imports+'} for "test"\n',encoding="utf8")
        shutil.copyfile(lib/"tools/consumer.mbt.txt",app/"public_test.mbt")
        checks={}
        for target in TARGETS:
            log=run([MOON,"test","--frozen","--package",client,"--target",target,"--deny-warn"],app)
            checks[target]=tests(log)
            require(checks[target]==4,"expected all four consumer tests")
        return {"module":module,"version":version,"archive":path.name,"files":len(names),
                "packages":packages,"sha256":sha(path),"tests":checks}


def package():
    with tempfile.TemporaryDirectory(dir=OUT) as name:
        build=Path(name)
        log=run([MOON,"package","--frozen","--target-dir",str(build)])
        (OUT/"package.log").write_text(log,encoding="utf8")
        files=list((build/"publish").glob("*.zip"))
        require(len(files)==1,"expected one moon package")
        path=OUT/files[0].name
        shutil.copyfile(files[0],path)
    return consumer(path)


def interfaces():
    return {str(p.relative_to(ROOT)):p.read_text(encoding="utf8") for p in
            [*ROOT.glob("*/pkg.generated.mbti"),*ROOT.glob("cmd/*/pkg.generated.mbti")]}


def verify(browser):
    OUT.mkdir(exist_ok=True,parents=True)
    summary=OUT/"summary.json"
    summary.write_text('{"pass":false,"status":"incomplete"}\n',encoding="utf8")
    data={"moon":run([MOON,"version","--all"]).strip(),"node":run([NODE,"--version"]).strip(),
          "python":sys.version.split()[0],"targets":{}}
    run([MOON,"fmt","--check"])
    before=interfaces()
    run([MOON,"info"])
    require(before==interfaces(),"generated interfaces are outdated, review moon info")
    for target in TARGETS:
        print("Checking",target,flush=True)
        for cmd in ("check","build"):
            run([MOON,cmd,"--target",target,"--frozen","--deny-warn"]+(["--release"] if cmd=="build" else []))
        total=tests(run([MOON,"test","--frozen","--target",target,"--deny-warn"]))
        release_total=tests(run([MOON,"test","--frozen","--target",target,"--release","--deny-warn"]))
        require(release_total==total,"debug/release test counts differ")
        demo=run([MOON,"run","cmd/demo","--target",target,"--frozen","--deny-warn"])
        require("Static replay" in demo and "Point contact" in demo,"demo incomplete")
        (OUT/f"demo-{target}.txt").write_text(demo,encoding="utf8")
        data["targets"][target]={"check":True,"release_build":True,"tests":total,"release_tests":release_total,"demo":True}
    run([MOON,"build","api","--release","--target","js","--frozen","--deny-warn"])
    print("Testing consumer of actual moon package",flush=True)
    data["consumer"]=package()
    data["count"]=count()
    data["comparisons"]={}
    for name in ["static","study","dynamics","crossing"]:
        print("Independent checks",name,flush=True)
        destination=OUT/(name+"-results.json")
        run([sys.executable,f"tools/{name}_oracle.py","--report",str(destination)])
        report=json.loads(destination.read_text(encoding="utf8"))
        require(report["pass"] and report["scalar_comparisons"]>0,name+" reference failed")
        data["comparisons"][name]=report["scalar_comparisons"]
    data["scalar_comparisons"]=sum(data["comparisons"].values())
    jobs=list((ROOT/"examples").glob("*.json"))
    for job in jobs:
        json.loads(run([NODE,"tools/run.mjs",str(job)]))
    data["examples"]=len(jobs)
    run([sys.executable,"tools/build_lab.py"])
    data["html_sha256"]=sha(ROOT/"web/SpanLab.html")
    if browser:
        print("Offline browser tests",flush=True)
        data["browser"]=json.loads(run([sys.executable,"tools/lab_smoke.py","--out",str(OUT/"screens")]))
        require(data["browser"]["pass"],"browser validation failed")
    else:
        data["browser"]="skipped"
    data["pass"]=True
    summary.write_text(json.dumps(data,indent=2)+"\n",encoding="utf8",newline="\n")
    print(json.dumps(data,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--browser",action="store_true")
    args=p.parse_args()
    verify(args.browser)
