#!/usr/bin/env python3
"""nrgflow - open NRG Ljubljana results in the RG flow viewer.

    nrgflow [DIR] [--port PORT] [--no-browser]
    nrgflow --export-html FILE

Serves the viewer and the calculation directories below DIR (default: the current directory) on 127.0.0.1 and opens
the browser. Every directory containing flow.json or annotated.dat is offered as a run. Files are served read-only;
only the solver outputs the viewer reads are accessible. PDF export renders the figure with matplotlib (flowfigure.py).

--export-html writes a self-contained page (all scripts inlined) that works from file:// without the server.
"""

import argparse
import http.server
import io
import json
import os
import socketserver
import sys
import threading
import urllib.parse
import webbrowser
from pathlib import Path

RUN_FILES = ["flow.json", "flow.jsonl", "annotated.dat", "param", "data", "td"]
TDAVG_FILES = ["td-avg.dat", "td-avg.json"]  # tdavg -c -j output (averaged thermodynamics and its provenance record)
SCRIPTS = ["qn.js", "parse.js", "model.js", "td.js", "analysis.js", "plot.js", "sweep.js", "figure.js", "app.js"]
MAX_DEPTH = 4
SKIP_DIRS = {".git", "node_modules", "__pycache__"}


def find_share():
    """Directory holding web/ and python/ (source tree or installed share/ljubljana/flowviewer)."""
    here = Path(__file__).resolve().parent
    for cand in (here.parent, here.parent / "share" / "ljubljana" / "flowviewer"):
        if (cand / "web" / "index.html").is_file() and (cand / "python" / "flowfigure.py").is_file():
            return cand
    sys.exit("nrgflow: cannot find the viewer files (web/index.html) next to " + str(here))


def scan_runs(root, td=False):
    """Directories below root with flow.json or annotated.dat, as paths relative to root. With td=True instead the
    sources of thermodynamics: directories with td (kind "td", e.g. reference calculations) or td-avg.json ("tdavg")."""
    runs = []
    root = Path(root)
    for dirpath, dirnames, filenames in os.walk(root):
        rel = Path(dirpath).relative_to(root)
        if len(rel.parts) >= MAX_DEPTH:
            dirnames[:] = []
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS and not d.startswith("."))
        p = rel.as_posix()
        if td:
            for kind, need, files in (("td", "td", ["td", "param"]), ("tdavg", "td-avg.json", TDAVG_FILES)):
                if need in filenames:
                    runs.append({"path": p, "kind": kind, "files": [f for f in files if f in filenames],
                                 "is_run": "flow.json" in filenames or "annotated.dat" in filenames})
            continue
        if "flow.json" in filenames or "annotated.dat" in filenames:
            files = [f for f in RUN_FILES if f in filenames]
            runs.append({"path": p, "name": Path(dirpath).name if p != "." else root.resolve().name, "files": files,
                         "has_flow": "flow.json" in files and "flow.jsonl" in files,
                         "mtime": max(os.path.getmtime(os.path.join(dirpath, f)) for f in files)})
    return runs


def export_html(share, out):
    """Write a self-contained viewer page."""
    web = share / "web"
    html = (web / "index.html").read_text(encoding="utf-8")
    css = (web / "flowviewer.css").read_text(encoding="utf-8")
    html = html.replace('<link rel="stylesheet" href="flowviewer.css">', "<style>\n" + css + "</style>")
    for s in SCRIPTS:
        js = (web / "js" / s).read_text(encoding="utf-8").replace("</script", "<\\/script")
        html = html.replace('<script src="js/%s"></script>' % s, "<script>\n" + js + "</script>")
    py = (share / "python" / "flowfigure.py").read_text(encoding="utf-8").replace("</script", "<\\/script")
    html = html.replace("</body>", '<script type="text/plain" id="flowfigure-src">' +
                        py.replace("&", "&amp;").replace("<", "&lt;") + "</script>\n</body>")
    Path(out).write_text(html, encoding="utf-8")


def make_handler(share, root):
    web = (share / "web").resolve()
    root = Path(root).resolve()

    class Handler(http.server.BaseHTTPRequestHandler):
        server_version = "nrgflow"

        def log_message(self, fmt, *args):  # quiet
            pass

        def send(self, code, body, ctype="text/plain; charset=utf-8"):
            if isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def run_file(self, query):
            rel = urllib.parse.parse_qs(query).get("path", [""])[0]
            p = (root / rel).resolve()
            if root != p and root not in p.parents or p.name not in RUN_FILES + TDAVG_FILES or not p.is_file():
                return None
            return p

        def do_GET(self):
            u = urllib.parse.urlparse(self.path)
            path = u.path
            if path == "/api/runs":
                return self.send(200, json.dumps(scan_runs(root)), "application/json")
            if path == "/api/td":
                return self.send(200, json.dumps(scan_runs(root, td=True)), "application/json")
            if path == "/api/file":
                p = self.run_file(u.query)
                return self.send(200, p.read_bytes(), "application/octet-stream") if p else self.send(404, "not found")
            if path == "/api/stat":
                p = self.run_file(u.query)
                if not p:
                    return self.send(404, "not found")
                st = p.stat()
                return self.send(200, json.dumps({"size": st.st_size, "mtime": st.st_mtime}), "application/json")
            if path == "/flowfigure.py":
                return self.send(200, (share / "python" / "flowfigure.py").read_bytes(), "text/x-python; charset=utf-8")
            if path in ("/", "/index.html"):
                path = "/index.html"
            p = (web / path.lstrip("/")).resolve()
            if web not in p.parents or not p.is_file():
                return self.send(404, "not found")
            ctype = {".html": "text/html", ".js": "text/javascript", ".css": "text/css"}.get(p.suffix, "application/octet-stream")
            return self.send(200, p.read_bytes(), ctype + "; charset=utf-8")

        def do_POST(self):
            u = urllib.parse.urlparse(self.path)
            if u.path != "/api/render":
                return self.send(404, "not found")
            fmt = urllib.parse.parse_qs(u.query).get("format", ["pdf"])[0]
            if fmt not in ("pdf", "png", "svg", "eps"):
                return self.send(400, "unsupported format")
            n = int(self.headers.get("Content-Length", 0))
            try:
                spec = json.loads(self.rfile.read(n))
                sys.path.insert(0, str(share / "python"))
                import flowfigure  # noqa: PLC0415  (requires matplotlib)
                buf = io.BytesIO()
                fig = flowfigure.render(spec)
                fig.savefig(buf, format=fmt, dpi=300)
                import matplotlib.pyplot as plt  # noqa: PLC0415
                plt.close(fig)
            except Exception as e:  # report to the browser
                return self.send(500, "render failed: %s" % e)
            ctypes = {"pdf": "application/pdf", "png": "image/png", "svg": "image/svg+xml", "eps": "application/postscript"}
            return self.send(200, buf.getvalue(), ctypes[fmt])

    return Handler


class Server(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True
    allow_reuse_address = True


def main(argv=None):
    ap = argparse.ArgumentParser(prog="nrgflow", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("\n\n", 2)[2])
    ap.add_argument("dir", nargs="?", default=".", help="directory with calculation results (default: .)")
    ap.add_argument("--port", type=int, default=0, help="port (default: any free port)")
    ap.add_argument("--no-browser", action="store_true", help="do not open a browser")
    ap.add_argument("--export-html", metavar="FILE", help="write a self-contained viewer page and exit")
    a = ap.parse_args(argv)
    share = find_share()
    if a.export_html:
        export_html(share, a.export_html)
        print(a.export_html)
        return 0
    root = Path(a.dir).resolve()
    if not root.is_dir():
        sys.exit("nrgflow: %s is not a directory" % a.dir)
    runs = scan_runs(root)
    httpd = Server(("127.0.0.1", a.port), make_handler(share, root))
    url = "http://127.0.0.1:%d/" % httpd.server_address[1]
    if runs:
        url += "?run=" + urllib.parse.quote(runs[0]["path"])
    print("nrgflow: serving %d run(s) from %s at %s (Ctrl-C to stop)" % (len(runs), root, url), flush=True)
    if not a.no_browser:
        threading.Timer(0.3, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
