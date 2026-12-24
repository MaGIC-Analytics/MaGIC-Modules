"""Headless-browser check of an assembled report with navbar menus and carried keys.

Python standard library only: it starts the browser's WebDriver server (chromedriver or
geckodriver, on PATH) and speaks the W3C WebDriver protocol over HTTP on the loopback address.
It opens the pages of the report from disk (file:// addresses), clicks the report's own links
and navigations, and writes what it observed as JSON; the test asserts on that file.

The report is the one assembled from the synthetic thirteen-page fixture (see the test), with
--landing 00_summary and the menus Differential (40, 50, 55) and Biology (60, 70, 80, 85).

Usage:
  python3 -I report_menus_check.py <chromium|firefox> <report dir> <out.json> [<shots dir>]

With a shots dir it also writes screenshots (light and dark at 1280 px with a menu open and an
entry hovered, light and dark at 800 px with the collapsed navbar opened) and measures the
navbar at 1280 px.
"""
import base64
import json
import os
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request

ELEMENT = "element-6066-11e4-a52e-4f735466cecf"

STATE = r"""
const navs = k => Array.from(document.querySelectorAll('.magic-tabs[data-magic-nav="' + k + '"]')).map(t => {
  const a = t.querySelector(':scope > ul.magic-nav a.nav-link.active');
  const sel = t.querySelector(':scope > .magic-nav-select select');
  return {active: a ? a.getAttribute('data-magic-key') : null,
          select: sel ? sel.options[sel.selectedIndex].textContent : null,
          shown: t.offsetParent !== null};
});
const links = {};
document.querySelectorAll('a[data-magic-test]').forEach(a => { links[a.getAttribute('data-magic-test')] = a.getAttribute('href'); });
return {
  page: location.pathname.split('/').pop(), search: location.search,
  cell_type: navs('cell_type'), contrast: navs('contrast'), links: links,
  navbar: Array.from(document.querySelectorAll('nav.navbar a.nav-link:not(.dropdown-toggle)')).map(a => a.getAttribute('href')),
  menu_items: Array.from(document.querySelectorAll('nav.navbar a.dropdown-item')).map(a => a.getAttribute('href')),
  brand: Array.from(document.querySelectorAll('nav.navbar a.navbar-brand')).map(a => a.getAttribute('href')),
  sitemap: Array.from(document.querySelectorAll('[data-magic-sitemap] a')).map(a => a.getAttribute('href')),
  active_menu_items: Array.from(document.querySelectorAll('nav.navbar a.dropdown-item.active')).map(a => a.getAttribute('href').split('?')[0]),
  active_toggles: Array.from(document.querySelectorAll('nav.navbar a.dropdown-toggle.active')).map(a => a.textContent.trim()),
  requests: performance.getEntriesByType('resource').map(e => e.name).filter(n => !/^(data|blob|about):/.test(n))
};
"""

NAVBAR = r"""
const nav = document.querySelector('nav.navbar');
const items = Array.from(document.querySelectorAll('nav.navbar .navbar-nav > li > a.nav-link'));
const logo = Array.from(document.querySelectorAll('nav.navbar img.navbar-logo')).find(i => i.offsetParent !== null);
const title = document.querySelector('nav.navbar .navbar-title');
const r = e => { const b = e.getBoundingClientRect(); return [Math.round(b.left), Math.round(b.top), Math.round(b.width), Math.round(b.height)]; };
return {
  width: window.innerWidth, navbar_height: Math.round(nav.getBoundingClientRect().height),
  item_rows: new Set(items.map(a => Math.round(a.getBoundingClientRect().top))).size,
  items: items.map(a => a.textContent.trim()), items_right: Math.round(Math.max(...items.map(a => a.getBoundingClientRect().right))),
  tools_left: Math.round(document.querySelector('.quarto-navbar-tools').getBoundingClientRect().left),
  logo: logo ? r(logo) : null, title: title ? [title.textContent.trim(), title.scrollWidth, title.clientWidth] : null,
  collapsed: getComputedStyle(document.querySelector('.navbar-toggler')).display !== 'none'
};
"""

COLOURS = r"""
const c = e => e ? (s => ({colour: s.color, background: s.backgroundColor}))(getComputedStyle(e)) : null;
const open = document.querySelector('nav.navbar .dropdown-menu.show');
return {
  dark: document.body.classList.contains('quarto-dark'),
  menu: c(open), toggle: c(document.querySelector('nav.navbar a.dropdown-toggle.show')),
  item: c(open && open.querySelector('a.dropdown-item:not(.active)')),
  active_item: c(open && open.querySelector('a.dropdown-item.active')),
  hovered_item: c(open && Array.from(open.querySelectorAll('a.dropdown-item')).find(a => a.matches(':hover')))
};
"""


def free_port():
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    return port


class Driver:
    def __init__(self, browser, width=1280, height=900):
        port = free_port()
        self.base = "http://127.0.0.1:%d" % port
        if browser == "chromium":
            cmd = ["chromedriver", "--port=%d" % port]
            caps = {"browserName": "chrome", "goog:chromeOptions": {"args": [
                "--headless=new", "--no-sandbox", "--disable-dev-shm-usage", "--disable-gpu",
                "--window-size=%d,%d" % (width, height), "--hide-scrollbars"]},
                "goog:loggingPrefs": {"browser": "ALL"}}
        else:
            cmd = ["geckodriver", "--port", str(port), "--host", "127.0.0.1"]
            caps = {"browserName": "firefox", "moz:firefoxOptions": {"args": ["-headless", "-width", str(width), "-height", str(height)]}}
        self.browser = browser
        self.proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for _ in range(100):
            try:
                self._call("GET", "/status")
                break
            except (urllib.error.URLError, ConnectionError, OSError):
                time.sleep(0.1)
        self.sid = self._call("POST", "/session", {"capabilities": {"alwaysMatch": caps}})["sessionId"]
        self.size(width, height)

    def _call(self, method, path, body=None):
        data = None if body is None else json.dumps(body).encode()
        req = urllib.request.Request(self.base + path, data=data, method=method, headers={"Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode() or "{}").get("value")
        except urllib.error.HTTPError as e:
            raise RuntimeError("%s %s: %s" % (method, path, e.read().decode()[:500]))

    def s(self, method, path, body=None):
        return self._call(method, "/session/%s%s" % (self.sid, path), body)

    def size(self, w, h):
        self.s("POST", "/window/rect", {"width": w, "height": h})
        # the viewport, not the window, is what the page sees: correct by the difference
        inner = self.js("return [window.innerWidth, window.innerHeight];")
        if inner and inner[0] != w:
            self.s("POST", "/window/rect", {"width": w + (w - inner[0]), "height": h + (h - inner[1])})

    def open(self, url):
        self.s("POST", "/url", {"url": url})
        time.sleep(1.0)

    def js(self, script, *args):
        return self.s("POST", "/execute/sync", {"script": script, "args": list(args)})

    def find(self, css):
        return self.s("POST", "/element", {"using": "css selector", "value": css})[ELEMENT]

    def click(self, css):
        self.s("POST", "/element/%s/click" % self.find(css), {})
        time.sleep(0.8)

    def hover(self, css):
        el = self.find(css)
        self.s("POST", "/actions", {"actions": [{"type": "pointer", "id": "mouse", "parameters": {"pointerType": "mouse"},
                                                 "actions": [{"type": "pointerMove", "origin": {ELEMENT: el}, "x": 0, "y": 0, "duration": 0}]}]})
        time.sleep(0.4)

    def shot(self, path):
        with open(path, "wb") as f:
            f.write(base64.b64decode(self.s("GET", "/screenshot")))

    def log_errors(self):
        if self.browser != "chromium":
            return None
        try:
            entries = self.s("POST", "/se/log", {"type": "browser"}) or []
        except RuntimeError:
            return None
        return [e.get("message", "") for e in entries if e.get("level") == "SEVERE"]

    def quit(self):
        try:
            self.s("DELETE", "")
        finally:
            self.proc.terminate()


def main():
    browser, report, out = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3]
    shots = sys.argv[4] if len(sys.argv) > 4 else None
    url = lambda page, query="": "file://%s/%s.html%s" % (report, page, query)
    d = Driver(browser)
    res = {"browser": browser, "version": None}
    try:
        res["version"] = d.js("return navigator.userAgent;")
        st = lambda: d.js(STATE)

        # 1. The cell-type page, opened alone: links as written, first entries active.
        d.open(url("50_pseudobulk_de"))
        res["de_initial"] = st()
        # 2. A cell type chosen in the first cell-type navigation.
        d.click("#de-ct-02-tab")
        res["de_nk"] = st()
        # 3. Another cell type, then a contrast inside its pane.
        d.click("#de-ct-03-tab")
        d.click("#de-t_cell-02-tab")
        res["de_t_c"] = st()
        # 4. Back to the cell type where that contrast was not tested.
        d.click("#de-ct-02-tab")
        res["de_nk_after_c"] = st()
        # 5. A menu entry followed through the navbar: open the menu, click the entry.
        d.click("nav.navbar .dropdown-toggle[id^='nav-menu-differential']")
        d.click("nav.navbar a.dropdown-item[href^='./55_pseudobulk_pathways.html']")
        res["pw_followed"] = st()
        # 6. The cell type chosen in the dropdown of the 7-entry navigation.
        d.js("const s = document.querySelector('.magic-tabs[data-magic-nav=\"cell_type\"] select'); s.selectedIndex = 4; s.dispatchEvent(new Event('change'));")
        time.sleep(0.8)
        res["pw_select"] = st()
        # 7. Pages opened with both keys.
        q = "?cell_type=t_cell&contrast=C_vs_B"
        for page in ["30_annotation", "40_composition", "10_qc_doublets", "00_summary", "index", "50_pseudobulk_de"]:
            d.open(url(page, q))
            res["opened_" + page] = st()
        # 8. A key a page does not have, and a key with a fragment in the address.
        d.open(url("50_pseudobulk_de", "?cell_type=monocyte&contrast=A_vs_B"))
        res["de_unknown"] = st()
        d.open(url("50_pseudobulk_de", "?contrast=C_vs_B&cell_type=NK_cell#results"))
        res["de_with_fragment"] = st()
        res["console_errors"] = d.log_errors()

        if shots:
            os.makedirs(shots, exist_ok=True)
            m = {}
            for scheme in ["light", "dark"]:
                def show(page, w):
                    # the colour scheme is set on every page opened (a file:// page keeps no choice)
                    d.size(w, 900)
                    d.open(url(page))
                    d.js("var dark = arguments[0]; if (document.body.classList.contains('quarto-dark') !== dark) window.quartoToggleColorScheme();", scheme == "dark")
                    time.sleep(0.5)
                name = lambda what: os.path.join(shots, "%s_%s_%s.png" % (browser, scheme, what))
                # 1280 px: the navbar closed, the menu holding the open page with another entry
                # hovered, the other menu from one of its pages, and the footer
                show("50_pseudobulk_de", 1280)
                m["navbar_1280_" + scheme] = d.js(NAVBAR)
                d.shot(name("1280_closed"))
                d.click("nav.navbar .dropdown-toggle[id^='nav-menu-differential']")
                d.hover("nav.navbar a.dropdown-item[href^='./40_composition.html']")
                m["colours_1280_" + scheme] = d.js(COLOURS)
                d.shot(name("1280_menu"))
                show("70_communication", 1280)
                d.click("nav.navbar .dropdown-toggle[id^='nav-menu-biology']")
                d.hover("nav.navbar a.dropdown-item[href^='./60_programs_tfs.html']")
                m["colours_1280_biology_" + scheme] = d.js(COLOURS)
                d.shot(name("1280_menu_biology"))
                show("20_integration", 1280)
                d.js("window.scrollTo(0, document.body.scrollHeight);")
                time.sleep(0.4)
                d.shot(name("1280_footer"))
                # 800 px: the collapsed navbar opened, a menu opened in it
                show("50_pseudobulk_de", 800)
                m["navbar_800_" + scheme] = d.js(NAVBAR)
                d.click("nav.navbar .navbar-toggler")
                d.click("nav.navbar .dropdown-toggle[id^='nav-menu-differential']")
                m["colours_800_" + scheme] = d.js(COLOURS)
                d.shot(name("800_menu"))
            res["measures"] = m
    finally:
        d.quit()
    with open(out, "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
