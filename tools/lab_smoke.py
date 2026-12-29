"""Exercise the standalone page over file:// with the browser network disabled."""
import argparse
import json
import os
import re
from pathlib import Path
from playwright.sync_api import expect, sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def check(page, path, out):
    errors, network = [], []
    page.on("pageerror",lambda e:errors.append(str(e)))
    page.on("request",lambda r:network.append(r.url) if r.url.startswith(("https:", "http:")) else None)
    page.set_default_timeout(6000)
    page.goto(path.as_uri())
    page.locator("#drawing svg").wait_for()
    require("8.3749" in page.inner_text("#metrics"),"wrong initial moment")
    require("8.125" in page.inner_text("#station"),"wrong peak coordinate")
    page.screenshot(path=out / "bridge.png")
    page.select_option("#probe","1")
    require("极限" in page.inner_text("#hint"), "lost shear limit")
    page.click("#min")
    page.click("#play")
    page.wait_for_timeout(210)
    if page.inner_text("#play") != "▶":
        page.click("#play")
    page.click("#case-bridge")
    page.locator("#scale").evaluate("(e)=>{e.value=150;e.dispatchEvent(new Event('input'))}")
    require("12.562" in page.inner_text("#metrics"),"scale did not affect statics")
    page.click("#reset")
    page.click("#case-crossing")
    require("1.663" in page.inner_text("#metrics"),"wrong dynamic amplification")
    page.locator("#scale").evaluate("(e)=>{e.value=50;e.dispatchEvent(new Event('input'))}")
    require("1.2411" in page.inner_text("#metrics"),"speed did not affect response")
    page.screenshot(path=out/"vibration.png")
    page.click("#case-bridge")
    for field in ("moment","shear","axial","shape"):
        page.click('[data-field="'+field+'"]')
    for name in ("sweep","portal","opensees","identify","stress","mesh"):
        page.click("#case-"+name)
        require(page.is_visible("#picture") and not page.is_visible("#error"),name)
        if name in ("portal","opensees"):
            page.screenshot(path=out/(name+".png"))
        if name=="sweep":
            require("9.630" in page.inner_text("#station"),"patch peak")
        if name=="identify":
            require("标准误" in page.inner_text("#table"),"missing uncertainty")
    for selector, marker in [("#table button","$NodeData"),("#svg","<svg"),("#save", "result_msh")]:
        with page.expect_download() as pending:
            page.click(selector)
        require(marker in pending.value.path().read_text(encoding="utf8"),"incomplete export")
    page.click("#edit")
    page.fill("#source",'{"operation":"mesh","operation":"static"}')
    page.click("#apply")
    require(page.is_visible("#editorError"),"duplicate keys accepted")
    page.set_input_files("#file",ROOT/"examples"/"cantilever.json")
    # Use Playwright's locator assertion, not JS string evaluation under CSP.
    expect(page.locator("#source")).to_have_value(re.compile(r'"members"\s*:'))
    page.click("#apply")
    require("1.0667" in page.inner_text("#metrics"),"imported cantilever")
    examples=sorted(p.stem for p in (ROOT/"examples").glob("*.json"))
    for name in examples:
        page.click("#edit")
        page.select_option("#example",name)
        page.click("#apply")
        require(not page.is_visible("#editor") and not page.is_visible("#error"),"invalid example "+name)
        require(len(page.text_content("#payload"))>15, "missing output for "+name)
    page.set_viewport_size({"width":390,"height":844})
    page.click("#case-bridge")
    require(page.evaluate("document.documentElement.scrollWidth <= innerWidth"),"mobile horizontal overflow")
    page.evaluate("window.scrollTo(0,0)")
    page.screenshot(path=out/"mobile.png")
    require(not errors and not network,(errors,network))
    return dict(examples=len(examples),external_requests=len(network),errors=len(errors),exports=3,
                viewport_widths=[1320,390],duplicate_rejected=True,local_import=True)


def run(path,out):
    out.mkdir(exist_ok=True,parents=True)
    with sync_playwright() as driver:
        settings = dict(headless=True)
        installed = Path(os.environ.get("PROGRAMFILES",""))/"Google/Chrome/Application/chrome.exe"
        if installed.is_file():
            settings["executable_path"]=str(installed)
        browser = driver.chromium.launch(**settings)
        try:
            page=browser.new_page(offline=True,viewport=dict(width=1320,height=1000))
            result=check(page,path.resolve(),out)
            return {"pass": True, "chromium":browser.version, **result}
        finally:
            browser.close()


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--page",type=Path,default=ROOT/"web/SpanLab.html")
    parser.add_argument("--out",type=Path,default=ROOT/"_build/lab")
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    report=json.dumps(run(args.page,args.out),indent=2)
    print(report)
    if args.report:
        args.report.write_text(report+"\n",encoding="utf8",newline="\n")
