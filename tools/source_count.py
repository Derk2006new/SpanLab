"""Count physical MoonBit source, excluding tests and all non-library paths."""
import json
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]


def count():
    packages={}
    for package in sorted(ROOT.iterdir()):
        if not (package/"moon.pkg").is_file() or package.name.startswith(("_",".")):
            continue
        if package.name in {"cmd","test","tests","examples","benchmark","tools","web","vendor"}:
            continue
        stats={"files":0,"source_lines":0,"non_delimiter_lines":0}
        for f in sorted(package.glob("*.mbt")):
            if f.name.endswith(("_test.mbt","_wbtest.mbt","_benchmark.mbt",".generated.mbt")):
                continue
            stats["files"]+=1
            for raw in f.read_text(encoding="utf8").splitlines():
                line=raw.split("//",1)[0].strip()
                if line:
                    stats["source_lines"]+=1
                    if re.search(r'[^\s{}\[\](),;]',line):
                        stats["non_delimiter_lines"]+=1
        packages[package.name]=stats
    return {"packages":packages,"total":{k:sum(d[k] for d in packages.values())
            for k in ("files","source_lines","non_delimiter_lines")}}


if __name__=="__main__":
    print(json.dumps(count(),indent=2))
