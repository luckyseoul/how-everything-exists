#!/usr/bin/env python3
"""Renders out/Sheet.dc.html to ../figures/from-a-ripple-to-a-cell.png, and out/Main.dc.html to out/main-phone.png for a look.

Needs playwright and a Chrome; set CHROME to its path if it isn't at /usr/bin/google-chrome.
"""
import os
from playwright.sync_api import sync_playwright

HERE = os.path.dirname(os.path.abspath(__file__))
FACES = "".join(f"@font-face{{font-family:'{fam}';font-weight:{w};src:url(file://{HERE}/fonts/{f}-latin-{w}-normal.woff2)}}"
                for fam, f in (("Barlow", "barlow"), ("Barlow Condensed", "barlow-condensed")) for w in (400, 500, 600, 700))
JOBS = [("Sheet", 816, 1056, 2, "../figures/from-a-ripple-to-a-cell.png"), ("Main", 390, 844, 2, "out/main-phone.png")]

with sync_playwright() as p:
    b = p.chromium.launch(executable_path=os.environ.get("CHROME", "/usr/bin/google-chrome"), args=["--no-sandbox", "--allow-file-access-from-files"])
    for name, w, h, scale, out in JOBS:
        src = open(f"{HERE}/out/{name}.dc.html", encoding="utf8").read().replace('<script src="./support.js"></script>', f"<style>{FACES}</style>")
        tmp = f"{HERE}/out/.{name}.html"
        open(tmp, "w", encoding="utf8").write(src)
        pg = b.new_page(viewport={"width": w, "height": h}, device_scale_factor=scale)
        pg.goto("file://"+tmp)
        pg.wait_for_timeout(700)
        wide = pg.evaluate("document.documentElement.scrollWidth")
        pg.screenshot(path=os.path.join(HERE, out), full_page=True)
        os.remove(tmp)
        print(out, "width", w, "content", wide, "" if wide <= w else "TOO WIDE")
    b.close()
