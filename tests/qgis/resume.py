"""Continue a saved model, without a screen: qpy.sh resume.py <run folder with data/> <new empty folder> [run] [near m]. The first folder is only read. Checks that nothing is downloaded that is there."""
import json, os, shutil, sys, time, traceback
from pathlib import Path
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); full = "run" in sys.argv; near = float(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "once" else None; bad = []; T = time.time()
class I:
    def __init__(s): s.w = QMainWindow(); s.w.resize(1400, 900); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
def ok(name, q, more=""): print("PASS" if q else "FAIL", name, more, flush=True); q or bad.append(name)
try:
    import vs3dt_wizard as z, vs3dt_sources as vs
    real = z.ROOT; z.ROOT = out; d = out / "runs" / src.name; d.mkdir(parents=True); shutil.copytree(src / "data", d / "data", copy_function=shutil.copy2); shutil.copy(real / "VS3DT_QGIS_Workflow.ipynb", out); [(out / n).symlink_to(real / n) for n in ("tools", "bin", "src")]
    if (src / "setup.json").exists(): shutil.copy2(src / "setup.json", d)
    before = {p: p.stat().st_mtime_ns for p in (d / "data").rglob("*") if p.is_file()}; calls = []; get = vs.get
    def spy(u, *a, **k): calls.append(u.split("/")[2]); return get(u, *a, **k)
    vs.get = spy; jobs = []; job = z.Guide.job; z.Guide.job = lambda s, t, *a, **k: (jobs.append(t), job(s, t, *a, **k))[1]
    g = z.start(I()); w = g.windows["outlet"]; w.grab().save(str(out / "outlet.png")); ok("saved models are listed", w.saved.count() == 1, w.saved.itemText(0)); t = time.time(); g.resume(w.saved.currentData()); ok("opens at the model", list(g.windows) == ["model"], f"{time.time() - t:.1f} s; {g.finished}")
    if "model" not in g.windows: print(g.error, list(g.windows)); raise SystemExit
    app.processEvents(); g.windows["model"].grab().save(str(out / "model.png")); g.hub.grab().save(str(out / "hub.png")); print(g.windows["model"].size.text())
    for k in ("elevation", "soils", "geology", "weather", "vegetation"):       # every window opens with its data and goes on to the model
        g.open(k); app.processEvents(); time.sleep(.1); app.processEvents(); w = g.windows[k]; n = w.note.text(); w.grab().save(str(out / f"{k}.png")); (w.next.click() if k == "elevation" else w.done_()); ok(f"{k}: no reading", list(g.windows) == ["model"], n[:160])
    import vs3dt_names; old = not vs3dt_names.read_layers(src / "data/watershed.gpkg")      # a setup from before 1.4.4 gets the names of its streams once
    ok("nothing was downloaded", (jobs == ["Reading the saved setup"] and not calls) or (old and jobs == ["Reading the saved setup", "Looking up the names of the streams"] and set(calls) == {"hydro.nationalmap.gov"}), f"{jobs} {calls}"); ok("map files are untouched", all(p.stat().st_mtime_ns == t for p, t in before.items() if p.suffix != ".csv" and p.exists() and not (old and p.name == "watershed.gpkg")))
    s = json.loads((d / "setup.json").read_text()); ok("the setup is saved after each step", "steps" in s and s["climate"]["start"])
    if full:
        for n in range(1 if "once" in sys.argv else 2):
            w = g.windows["model"]; near and w.near.setValue(int(near)); n and w.near.setValue(int(w.near.value() * 1.3)); w.far.setValue(int(w.near.value() * 2.5)); print(w.size.text()); g.hub.log.clear(); lines = []; say = g.say
            def stamp(t, say=say): lines.append((time.time(), str(t))); say(t)
            g.say = stamp; t = time.time(); w.run_(); g.say = say; log = g.hub.log.toPlainText(); (out / f"run{n + 1}.log").write_text(log); ok(f"run {n + 1}", "The run is complete" in log, f"{time.time() - t:.0f} s"); [print(f"   {b - a:6.1f} s {x.strip()[:60]}") for (a, x), (b, _) in zip(lines, lines[1:] + [(time.time(), "")]) if x.startswith("\n")]; print("   " + "\n   ".join(l for l in log.split("\n") if "already" in l or "rror of" in l or "Streamflow" in l))
            if "The run is complete" not in log: print(log[-1500:]); break
            if n: ok("the second run reads no soils", log.count("already") >= 2 and "properties read" not in log)
except SystemExit: bad.append("error")
except Exception: traceback.print_exc(); bad.append("error")
print("FAILED: " + ", ".join(bad) if bad else "ALL PASS", f"{time.time() - T:.0f} s"); sys.stdout.flush(); os._exit(bool(bad))
