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
        found = [text for text in errors.all_inner_texts() if "Error" in text]
        if not page.evaluate(LAST_CELL_DONE):
            found.append("Not all cells were run")
        print("%-24s %3.0f s  %d figures, %d tables, %d sliders  %s" % (
            name, time.time() - start, page.locator(".jp-CodeCell img").count(),
            page.locator(".jp-CodeCell table").count(), page.locator(".noUi-handle").count(),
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
        for name in names:
            errors += ["%s: %s" % (name, text) for text in run(browser, address, name)]
        browser.close()
    server.shutdown()

    if errors or not names:
        sys.exit("\n".join(errors) or "No notebooks were found")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
