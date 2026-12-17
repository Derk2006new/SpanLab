"""Make local, verifiable deliverables from the committed tree. No publication."""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

from verify import ROOT, require, sha

GIT=shutil.which("git") or "git"


def git(*args):
    return subprocess.run([GIT,*args],cwd=ROOT,encoding="utf8",capture_output=True,check=True).stdout.strip()


def check_links(project):
    for file in project.rglob("*.md"):
        for target in re.findall(r"\]\(([^)]+)\)",file.read_text(encoding="utf8")):
            if target.startswith(("http:", "https:", "#", "mailto:")):
                continue
            require((file.parent/target.split("#")[0]).exists(), f"missing {target} in {file.name}")


def run():
    require(not git("status","--porcelain"),"release requires a clean snapshot")
    commit=git("rev-parse","HEAD")
    branch=git("branch","--show-current")
    require(bool(branch),"a named branch is required for the local history bundle")
    version=re.search(r'^version\s*=\s*"([^"]+)"',(ROOT/"moon.mod").read_text(encoding="utf8"),re.M)[1]
    require(re.fullmatch(r"\d+\.\d+\.\d+",version),"unexpected release version")
    label="SpanLab-"+version
    out=ROOT/"_build/releases"/version
    with tempfile.TemporaryDirectory(prefix="spanlab-release-",dir=ROOT.parent) as folder:
        tmp=Path(folder)
        release=tmp/"deliverables"
        release.mkdir()
        source=release/(label+"-source.zip")
        history=release/(label+".bundle")
        git("archive","--format=zip","--prefix=SpanLab/","-o",str(source),commit)
        git("bundle","create",str(history),"HEAD",branch)
        git("bundle","verify",str(history))
        require(commit+" HEAD" in git("bundle","list-heads",str(history)),"bundle mismatch")
        with zipfile.ZipFile(source) as z:
            require(z.testzip() is None and "SpanLab/moon.mod" in z.namelist(),"invalid source zip")
            z.extractall(tmp)
            sources=z.namelist()
        clean=tmp/"SpanLab"
        check_links(clean)
        print("Verifying extracted source archive",commit,flush=True)
        env={**os.environ,"PYTHONUTF8":"1"}
        subprocess.run([sys.executable,"tools/verify.py","--browser"],cwd=clean,env=env,check=True)
        results=clean/"_build/validation"
        data=json.loads((results/"summary.json").read_text(encoding="utf8"))
        require(data["pass"] and data["browser"]["pass"],"missing verification result")
        for name in data["comparisons"]:
            actual=json.loads((results/(name+"-results.json")).read_text(encoding="utf8"))
            recorded=json.loads((clean/"docs"/(name+"-results.json")).read_text(encoding="utf8"))
            require(recorded["scalar_comparisons"]==actual["scalar_comparisons"],"stale reference count")
        data.update(source_commit=commit,commits=int(git("rev-list","--count",commit)),
                    source_sha256=sha(source),bundle_sha256=sha(history),
                    source_files=len(sources),clean_archive_rebuild=True)
        (release/"verification.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf8",newline="\n")
        html=release/(label+".html")
        shutil.copyfile(clean/"web/SpanLab.html",html)
        package=release/data["consumer"]["archive"]
        shutil.copyfile(results/package.name,package)
        require(sha(package)==data["consumer"]["sha256"] and sha(html)==data["html_sha256"],"hash mismatch")
        for name in ["bridge","vibration","mobile"]:
            shutil.copyfile(results/f"screens/{name}.png",release/(name+".png"))
        combined=release/(label+".zip")
        with zipfile.ZipFile(combined,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=8) as z:
            for f in sources:
                if not f.endswith("/"):
                    z.write(tmp/f,f)
            z.write(html,"SpanLab/web/SpanLab.html")
            for f in [package,history,release/"verification.json"]:
                z.write(f,"evidence/"+f.name)
            for pattern in ["*-results.json","demo-*.txt","screens/*.png"]:
                for f in sorted(results.glob(pattern)):
                    z.write(f,"evidence/"+f.name)
        with zipfile.ZipFile(combined) as z:
            require(z.testzip() is None,"combined zip corrupted")
            for name in sources:
                if not name.endswith("/"):
                    require(z.read(name)==(tmp/name).read_bytes(),"source mismatch")
        require(git("rev-parse","HEAD")==commit and not git("status","--porcelain"),"source changed during release")
        manifest="".join(sha(p)+"  "+p.name+"\n" for p in sorted(release.iterdir()))
        (release/"SHA256SUMS").write_text(manifest,encoding="utf8",newline="\n")
        out.mkdir(parents=True,exist_ok=True)
        for p in release.iterdir():
            shutil.copyfile(p,out/p.name)
            require(sha(p)==sha(out/p.name),"release copy failed")
        print("Local release:",out)


if __name__=="__main__":
    run()
