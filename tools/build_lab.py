"""Bundle the tested MoonBit JS artifact with local examples. No web server required."""
import base64
from pathlib import Path
from html import escape
import json

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"


def text(path):
    return path.read_text(encoding="utf8")


def build():
    library = (ROOT / "_build/js/release/build/api/api.js").read_bytes()
    cases = {p.stem:json.loads(text(p)) for p in sorted((ROOT / "examples").glob("*.json"))}
    licenses = [ROOT / "LICENSE", *sorted((ROOT / "licenses").glob("MoonBit-*"))]
    markup = text(WEB/"template.html").replace("/*STYLE*/", text(WEB/"lab.css"))
    app="\n".join(text(WEB/name) for name in ("drawing.js","crossing.js","lab.js"))
    markup = markup.replace("/*APP*/", app)
    markup = markup.replace("__LIBRARY__", base64.b64encode(library).decode("ascii"))
    markup = markup.replace("__EXAMPLES__", json.dumps(cases,ensure_ascii=False).replace("<",r"\u003c"))
    markup = markup.replace("__LICENSES__", escape("\n\n".join(text(p) for p in licenses)))
    page = WEB/"SpanLab.html"
    page.write_text(markup,encoding="utf8",newline="\n")
    print(f"web/SpanLab.html ({page.stat().st_size} bytes, {len(cases)} examples)")


if __name__ == "__main__":
    build()
