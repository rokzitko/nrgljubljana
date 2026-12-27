#!/usr/bin/env python3
"""Tests of nrgflow (run discovery, server, standalone page) and flowfigure (matplotlib rendering).

    test_python.py [NODE]

With the Node.js executable NODE, the rendering test builds figure.json for the qs_siam fixture with test/headless.js
(the viewer code) and renders it; without NODE, or when matplotlib is not installed, the rendering test is skipped.
It is also skipped where NODE is absent: CMake stores the path when the build is configured, and another host may
run the tests.
"""

import json
import shutil
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "python"))
import nrgflow  # noqa: E402

NODE = shutil.which(sys.argv.pop(1)) if len(sys.argv) > 1 else None


class NrgflowTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        shutil.copytree(HERE / "fixtures" / "qs_siam", cls.tmp / "runs" / "qs_siam")
        legacy = cls.tmp / "runs" / "deep" / "legacy"
        legacy.mkdir(parents=True)
        for f in ("annotated.dat", "param", "data"):
            shutil.copy(HERE / "fixtures" / "qs_siam" / f, legacy / f)
        (cls.tmp / "secret.txt").write_text("secret")
        avg = cls.tmp / "runs" / "avg"
        avg.mkdir()
        (avg / "td-avg.dat").write_text("# T <Sz^2>\n1 0.25\n")
        (avg / "td-avg.json").write_text('{"format": "nrgljubljana-tdavg"}')
        (avg / "notes.txt").write_text("not served")
        share = nrgflow.find_share()
        cls.httpd = nrgflow.Server(("127.0.0.1", 0), nrgflow.make_handler(share, cls.tmp / "runs"))
        cls.url = "http://127.0.0.1:%d/" % cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        shutil.rmtree(cls.tmp)

    def get(self, path):
        with urllib.request.urlopen(self.url + path) as r:
            return r.read()

    def status(self, path):
        try:
            return urllib.request.urlopen(self.url + path).status
        except urllib.error.HTTPError as e:
            with e:
                return e.code

    def test_scan(self):
        runs = {r["path"]: r for r in nrgflow.scan_runs(self.tmp / "runs")}
        self.assertEqual(set(runs), {"qs_siam", "deep/legacy"})
        self.assertTrue(runs["qs_siam"]["has_flow"])
        self.assertFalse(runs["deep/legacy"]["has_flow"])
        self.assertEqual(runs["deep/legacy"]["files"], ["annotated.dat", "param", "data"])

    def test_api(self):
        self.assertEqual(len(json.loads(self.get("api/runs"))), 2)
        self.assertEqual(json.loads(self.get("api/file?path=qs_siam/flow.json"))["symtype"], "QS")
        self.assertIn(b"size", self.get("api/stat?path=qs_siam/flow.jsonl"))
        self.assertIn(b"<title>", self.get(""))
        self.assertIn(b"FV.buildFigure", self.get("js/figure.js"))
        self.assertIn(b"def render", self.get("flowfigure.py"))

    def test_td_sources(self):
        td = {(e["path"], e["kind"]): e for e in json.loads(self.get("api/td"))}
        self.assertEqual(set(td), {("qs_siam", "td"), ("avg", "tdavg")})
        self.assertEqual(td[("qs_siam", "td")]["files"], ["td", "param"])
        self.assertTrue(td[("qs_siam", "td")]["is_run"])
        self.assertFalse(td[("avg", "tdavg")]["is_run"])
        self.assertIn(b"nrgljubljana-tdavg", self.get("api/file?path=avg/td-avg.json"))
        self.assertIn(b"0.25", self.get("api/file?path=avg/td-avg.dat"))
        self.assertEqual(self.status("api/file?path=avg/notes.txt"), 404)

    def test_confinement(self):
        for p in ("api/file?path=../secret.txt", "api/file?path=qs_siam/../../secret.txt", "api/file?path=/etc/passwd",
                  "api/file?path=qs_siam/nonexistent", "../secret.txt", "js/../../python/nrgflow.py"):
            self.assertEqual(self.status(p), 404, p)

    def test_export_html(self):
        out = self.tmp / "viewer.html"
        nrgflow.export_html(nrgflow.find_share(), out)
        html = out.read_text()
        self.assertNotIn('src="js/', html)
        self.assertNotIn('href="flowviewer.css"', html)
        self.assertIn('id="flowfigure-src"', html)
        self.assertEqual(html.count("<script>"), len(nrgflow.SCRIPTS))


@unittest.skipIf(NODE is None, "Node.js not given, or absent on this host")
class RenderTest(unittest.TestCase):
    def test_render(self):
        try:
            import flowfigure
        except ImportError as e:
            self.skipTest("matplotlib not available: %s" % e)
        import subprocess
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp)
        FIGURE = str(Path(tmp) / "figure.json")
        subprocess.run([NODE, str(HERE / "headless.js"), str(HERE / "fixtures" / "qs_siam"), FIGURE], check=True)
        spec = json.loads(Path(FIGURE).read_text())
        fig = flowfigure.render(spec)
        w, h = fig.get_size_inches()
        self.assertAlmostEqual(w * 72, spec["figure"]["width_pt"], places=6)
        self.assertAlmostEqual(h * 72, spec["figure"]["height_pt"], places=6)
        ax = fig.axes[0]
        self.assertEqual(len(ax.lines), len(spec["figure"]["panels"][0]["series"]))
        self.assertEqual(list(ax.get_xticks()), spec["figure"]["xaxis"]["ticks"])
        with tempfile.TemporaryDirectory() as d:
            for ext in ("pdf", "svg", "png"):
                p = Path(d) / ("f." + ext)
                fig.savefig(p)
                self.assertGreater(p.stat().st_size, 1000)
            # the downloaded script renders its sibling JSON without arguments
            shutil.copy(FIGURE, Path(d) / "fig.json")
            shutil.copy(HERE.parent / "python" / "flowfigure.py", Path(d) / "fig.py")
            subprocess.run([sys.executable, str(Path(d) / "fig.py")], check=True, capture_output=True)
            self.assertTrue((Path(d) / "fig.pdf").stat().st_size > 1000)

    def test_render_thermodynamics(self):
        try:
            import flowfigure
        except ImportError as e:
            self.skipTest("matplotlib not available: %s" % e)
        import subprocess
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp)
        state = tmp / "state.json"
        state.write_text(json.dumps({"view": {"td": {"show": True, "panels": [{"expr": "Sz2"}, {"expr": "S/ln2", "hlines": "1"}]}}}))
        subprocess.run([NODE, str(HERE / "headless.js"), str(HERE / "fixtures" / "qs_siam"), str(tmp / "f.json"), str(state)],
                       check=True)
        spec = json.loads((tmp / "f.json").read_text())
        self.assertEqual([p["name"] for p in spec["td_files"]], ["qs_siam/param", "qs_siam/td"])
        fig = flowfigure.render(spec)
        self.assertEqual(len(fig.axes), 3)
        # shared x axis; tick labels only on the bottom panel
        self.assertEqual({a.get_xlim() for a in fig.axes}, {fig.axes[0].get_xlim()})
        self.assertEqual([t.get_text() for t in fig.axes[0].get_xticklabels()], [""] * len(fig.axes[0].get_xticks()))
        self.assertEqual(len(fig.axes[2].lines), 2)  # curve and reference line


class DashTest(unittest.TestCase):
    def test_line_styles(self):
        try:
            import flowfigure
        except ImportError as e:
            self.skipTest("matplotlib not available: %s" % e)
        self.assertEqual(flowfigure._ls(None), "-")
        self.assertEqual(flowfigure._ls("4,2"), (0, (4.0, 2.0)))
        self.assertEqual(flowfigure._ls("2 1 3"), (0, (2.0, 1.0, 3.0, 2.0, 1.0, 3.0)))  # odd: repeated, as in SVG
        fig = {"width_pt": 200, "height_pt": 150, "font": {"family": "serif", "generic": "serif", "size": 9},
               "margins": {"left": 30, "right": 6, "top": 6, "bottom": 25}, "gap_pt": 4, "title": "",
               "xaxis": {"min": 0, "max": 1, "log": False, "label": "x", "ticks": [0, 1], "ticklabels": ["0", "1"]},
               "panels": [{"ratio": 1, "yaxis": {"min": 0, "max": 1, "log": False, "label": "y", "ticks": [0, 1],
                                                 "ticklabels": ["0", "1"]},
                           "series": [{"x": [0, 1], "y": [0, 1], "color": "#000", "lw": 1, "dash": "4,2", "ms": 0}],
                           "legend": {"entries": [{"label": "a", "color": "#000", "lw": 1, "dash": "4,2"}], "loc": "upper left"},
                           "texts": [], "hlines": [{"y": 0.5, "color": "#888", "lw": 0.5, "dash": "1,2"}]}]}
        f = flowfigure.render(fig)
        ax = f.axes[0]
        line = [ln for ln in ax.lines if list(ln.get_ydata()) == [0, 1]][0]
        hline = [ln for ln in ax.lines if list(ln.get_ydata()) == [0.5, 0.5]][0]
        # dash lengths in pt, not scaled by the line width (as stroke-dasharray in the SVG of the viewer)
        self.assertEqual(tuple(line._dash_pattern[1]), (4.0, 2.0))
        self.assertEqual(tuple(hline._dash_pattern[1]), (1.0, 2.0))


class LogAxisTest(unittest.TestCase):
    def test_no_automatic_minor_labels(self):
        """A log axis spanning less than a decade gets no matplotlib-generated minor tick labels (they used to
        overlap the y label and run off the left edge)."""
        try:
            import flowfigure
        except ImportError as e:
            self.skipTest("matplotlib not available: %s" % e)
        fig = {"width_pt": 200, "height_pt": 150, "font": {"family": "serif", "generic": "serif", "size": 9},
               "margins": {"left": 30, "right": 6, "top": 6, "bottom": 25}, "gap_pt": 4, "title": "",
               "xaxis": {"min": 0, "max": 1, "log": False, "label": "x", "ticks": [0, 1], "ticklabels": ["0", "1"]},
               "panels": [{"ratio": 1, "yaxis": {"min": 2, "max": 30, "log": True, "label": "y", "ticks": [5, 10, 20],
                                                 "ticklabels": ["5", "10", "20"], "minor": [2, 3, 4, 6, 7, 8, 9, 30]},
                           "series": [], "texts": [], "hlines": []}]}
        f = flowfigure.render(fig)
        f.canvas.draw()
        ax = f.axes[0]
        self.assertEqual([t.get_text() for t in ax.get_yticklabels() if t.get_visible() and t.get_text()],
                         ["5", "10", "20"])
        self.assertTrue(all(not t.get_text() for t in ax.get_yticklabels(minor=True)))


if __name__ == "__main__":
    unittest.main(verbosity=2)
