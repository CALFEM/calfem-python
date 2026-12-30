"""
Run the exercises on a site from build.py in Chrome, and stop if one of them gives an error.

    python docs/exercises/run_in_browser.py site/jupyter [notebook ...]

Needs Chrome and the package playwright.
"""

import functools
import http.server
import sys
import threading
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

root_dir = Path(__file__).resolve().parent.parent.parent

BUSY = """() => [...document.querySelectorAll('.jp-InputPrompt')]
                .some(prompt => prompt.textContent.includes('*'))"""
NO_KERNEL = """() => !/(No Kernel|Unknown|Connecting|Initializing)/.test(
                      document.querySelector('.jp-NotebookPanel-toolbar').innerText)"""
LAST_CELL_DONE = """() => [...document.querySelectorAll('.jp-CodeCell .jp-InputPrompt')]
                          .every(prompt => /[0-9]/.test(prompt.textContent))"""


class Handler(http.server.SimpleHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *args):
        pass


class Server(http.server.ThreadingHTTPServer):
    request_queue_size = 256
    daemon_threads = True


OUTPUTS = """() => [...document.querySelectorAll('.widget-output')].map(output => output.innerText
                 + [...output.querySelectorAll('img')].map(image => image.src).join()).join()"""


# A quarter of a plate with a hole, in two parts, in the geometry editor without a notebook
DRAWING = """async (code) => {
    const line = (points) => ({type: 'Spline', points, marker: 0, fixed: true});
    const arc = (points) => ({type: 'Circle', points, marker: 0, fixed: true});
    window.sent = null;
    const values = {_move: null, _grid: 5, continuous_update: false, _state: {
        points: {0: [0, 0], 1: [30, 0], 2: [200, 0], 3: [200, 100], 4: [0, 100], 5: [0, 30],
                 6: [30/Math.sqrt(2), 30/Math.sqrt(2)]},
        curves: {0: line([1, 2]), 1: line([2, 3]), 2: line([4, 3]), 3: line([5, 4]), 4: line([6, 3]),
                 5: arc([1, 0, 6]), 6: arc([6, 0, 5])},
        surfaces: [{id: 0, outer: [0, 1, 4, 5], holes: []}, {id: 1, outer: [4, 2, 3, 6], holes: []}]}};
    const model = {get: (name) => values[name], on: () => {}, save_changes: () => {},
                   set: (name, value) => { values[name] = value; window.sent = value; }};
    const url = URL.createObjectURL(new Blob([code], {type: 'text/javascript'}));
    (await import(url)).default.render({model, el: document.body});
}"""


def check_drawing(browser):
    """Move points in the geometry editor. Returns the errors."""
    page = browser.new_page(viewport={"width": 700, "height": 500})
    page.evaluate(DRAWING, (root_dir / "src/calfem/geometry_editor.js").read_text(encoding="utf-8"))

    def drag(point, dx, dy):
        page.evaluate("() => { window.sent = null; }")
        box = page.locator("[data-point='%d']" % point).bounding_box()
        x, y = box["x"] + box["width"]/2, box["y"] + box["height"]/2
        page.mouse.move(x, y)
        page.mouse.down()
        page.mouse.move(x + dx, y + dy, steps=5)
        page.mouse.up()
        return page.evaluate("() => window.sent")

    found = []
    state = drag(1, 40, 0)
    if state is None:
        found.append("The hole can not be changed")
    else:
        points = state["points"]
        radii = [(points[i][0]**2 + points[i][1]**2)**0.5 for i in "156"]
        if radii[0] <= 30 or max(radii) - min(radii) > 1e-6:
            found.append("The hole is not a circle: %s" % radii)
    if drag(4, 400, 400) is not None or "Two lines cross" not in page.inner_text("body"):
        found.append("Lines that cross are not found")
    page.close()
    print("Drawing in the geometry editor:", "ERROR" if found else "ok", flush=True)
    return found


def move_points(page):
    """Drag the first point in each geometry editor. Returns the errors."""
    found = []
    editors = page.locator(".calfem-geometry-editor")
    for i in range(editors.count()):
        before = page.evaluate(OUTPUTS)
        box = editors.nth(i).locator("circle[r='6']").first.bounding_box()
        x, y = box["x"] + box["width"]/2, box["y"] + box["height"]/2
        page.mouse.move(x, y)
        page.mouse.down()
        page.mouse.move(x + 40, y - 50, steps=5)
        page.mouse.up()
        for _ in range(100):
            if page.evaluate(OUTPUTS) != before:
                break
            page.wait_for_timeout(100)
        else:
            found.append("The result did not change when a point was moved")
    return found


def run(browser, address, name, limit=180):
    """Run one notebook. Returns the errors in it."""
    start = time.time()
    # High enough to show all cells, since JupyterLab only draws those that can be seen
    page = browser.new_page(viewport={"width": 1000, "height": 12000})
    try:
        page.goto("%s/lab/index.html?path=%s" % (address, name))
        page.wait_for_selector(".jp-Notebook .jp-CodeCell", timeout=60000)
        page.wait_for_function(NO_KERNEL, timeout=60000)
        page.wait_for_timeout(3000)
        page.click("text=Run >> nth=0")
        page.click("text=Run All Cells >> nth=0")
        page.wait_for_timeout(2000)
        page.wait_for_function("() => !(%s)()" % BUSY, timeout=1000*limit)
        page.wait_for_timeout(1000)

        errors = page.locator('.jp-OutputArea-output[data-mime-type="application/vnd.jupyter.stderr"],'
                              '.jp-OutputArea-output[data-mime-type="application/vnd.jupyter.error"]')
        found = move_points(page)
        found += [text for text in errors.all_inner_texts() if "Error" in text]
        if not page.evaluate(LAST_CELL_DONE):
            found.append("Not all cells were run")
        print("%-24s %3.0f s  %d figures, %d tables, %d sliders, %d editors  %s" % (
            name, time.time() - start, page.locator(".jp-CodeCell img").count(),
            page.locator(".jp-CodeCell table").count(), page.locator(".noUi-handle").count(),
            page.locator(".calfem-geometry-editor").count(),
            "ERROR" if found else "ok"), flush=True)
        return found
    finally:
        page.close()


def main(site_dir, names):
    names = names or sorted(path.name for path in (Path(site_dir)/"files").glob("*.ipynb"))
    server = Server(("127.0.0.1", 0), functools.partial(Handler, directory=site_dir))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    address = "http://127.0.0.1:%d" % server.server_port

    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel="chrome")
        errors += check_drawing(browser)
        for name in names:
            errors += ["%s: %s" % (name, text) for text in run(browser, address, name)]
        browser.close()
    server.shutdown()

    if errors or not names:
        sys.exit("\n".join(errors) or "No notebooks were found")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
