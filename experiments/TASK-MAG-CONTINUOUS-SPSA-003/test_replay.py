"""Offline layout and interaction smoke test for our local playback."""

def run_check():
    from playwright.sync_api import sync_playwright
    from pathlib import Path
    import sys
    here=Path(__file__).resolve().parent
    preview="--preview" in sys.argv
    doc=here/("local/preview.html" if preview else "results/replay.html")
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path=r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
              headless=True,args=["--disable-gpu","--no-first-run","--disable-extensions"])
        page=browser.new_page(viewport={"width":1200,"height":950},offline=True)
        errors=[]
        page.on("pageerror",lambda m:errors.append(str(m)))
        page.goto(doc.as_uri())
        page.set_default_timeout(15000)
        for w in [1200,375,320]:
            page.set_viewport_size(dict(width=w,height=960))
            page.wait_for_timeout(150)
            assert page.evaluate("document.documentElement.scrollWidth<=window.innerWidth"),w
            page.locator("#frame").fill("48")
            assert "4.80" in page.locator("#time").inner_text()
            if w==1200:
                (here/"local").mkdir(exist_ok=True)
                page.screenshot(path=str(here/"local"/"playback.png"),full_page=True)
            page.locator("#play").click()
            page.wait_for_timeout(350)
            page.locator("#play").click()
            assert int(page.locator("#frame").input_value())>48
        if not preview:
            for env in ["nominal","low","high","H1","H2","H3"]:
                page.select_option("#env",env)
                for g in "AFDN":
                    page.select_option("#design",g)
                    assert page.locator("#stats1 h2").inner_text().startswith(g)
                    page.locator("#frame").fill("240")
                    assert "8.00" in page.locator("#time").inner_text()
        assert not errors,errors
        print("Offline checks passed",doc.name)
        browser.close()

if __name__=='__main__':
    run_check()
