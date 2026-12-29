"""Install the plugin ZIP with the code of the QGIS Plugin Manager, and use it, without a screen: QGIS_CUSTOM_CONFIG_PATH=<new folder> VS3DT_ZIP=.. VS3DT_HOME=.. VS3DT_OUT=.. qpy.sh plugin_install.py

Never start the QGIS program itself with a new profile for a test: at its start it writes a new master password to the keychain of the user."""
import os, sys, time, traceback, json
from pathlib import Path
from unittest.mock import MagicMock
assert os.environ.get("QGIS_CUSTOM_CONFIG_PATH"), "set QGIS_CUSTOM_CONFIG_PATH to a new folder"
from qgis.PyQt.QtCore import QCoreApplication
from qgis.PyQt.QtWidgets import QApplication, QMainWindow, QMessageBox
from qgis.core import Qgis, QgsApplication, QgsSettings
from qgis.gui import QgsMapCanvas, QgsMessageBar
app = QgsApplication([], True); app.initQgis()
class Iface(MagicMock):
    pass
iface = Iface(); W = QMainWindow(); W.resize(1200, 800); C = QgsMapCanvas(); W.setCentralWidget(C); BAR = QgsMessageBar(); W.show()
iface.mainWindow = lambda: W; iface.mapCanvas = lambda: C; iface.messageBar = lambda: BAR
iface.addPluginToMenu = lambda m, a: W.menuBar().addAction(a); iface.removePluginMenu = lambda m, a: W.menuBar().removeAction(a); TB = W.addToolBar("x"); iface.addToolBarIcon = TB.addAction; iface.removeToolBarIcon = TB.removeAction
import qgis.utils
qgis.utils.iface = iface; plugins = qgis.utils.plugins; _q = os.path.dirname(os.path.dirname(sys.executable)) + '/Resources/qgis/python'; sys.path += [_q]
sys.path[:0] = [QgsApplication.qgisSettingsDirPath() + "python/plugins", QgsApplication.pkgDataPath() + "/python/plugins"]; qgis.utils.plugin_paths = sys.path[:2]
Z, HOME, OUT = (os.environ[k] for k in ("VS3DT_ZIP", "VS3DT_HOME", "VS3DT_OUT"))
R = {"qgis": Qgis.version()}
def go():
    try:
        for n in ("information", "warning", "critical", "question"): setattr(QMessageBox, n, staticmethod(lambda *a, n=n, **k: (R.setdefault("boxes", []).append(f"{n}: {a[-1]}"), QMessageBox.StandardButton.Yes)[1]))
        QMessageBox.exec = lambda b: (R.setdefault("boxes", []).append(f"{b.windowTitle()}: {b.text()}"), 0)[1]; QMessageBox.exec_ = QMessageBox.exec
        QgsSettings().setValue("vs3dt/home", HOME); Path(HOME).mkdir(parents=True, exist_ok=True)
        import zipfile                             # what the Plugin Manager does with a ZIP: unpack, then find, load and start
        d = Path(qgis.utils.plugin_paths[0]); d.mkdir(parents=True, exist_ok=True); zipfile.ZipFile(Z).extractall(d); qgis.utils.updateAvailablePlugins(); R["version"] = qgis.utils.pluginMetadata("vs3dt", "version"); qgis.utils.loadPlugin("vs3dt"); qgis.utils.startPlugin("vs3dt")
        R["installed"] = "vs3dt" in qgis.utils.available_plugins; R["active"] = "vs3dt" in plugins
        p = plugins["vs3dt"]; R["menu"] = [a.text() for a, _ in p.actions]; R["icon"] = not p.actions[0][0].icon().isNull()
        h = p.home(); R["home"] = str(h); R["had_program"] = p.ready(h)
        if not R["had_program"]:
            p.compile(then=lambda: R.__setitem__("compiled", True)); t = time.time()
            while p.task is not None and time.time() - t < 240: QCoreApplication.processEvents(); time.sleep(.05)
            R["compile_seconds"] = round(time.time() - t)
        R["ready"] = p.ready(h); R["programs"] = sorted(x.name for x in (h / "bin").iterdir())
        p.guide(); t = time.time()
        while p.task is not None and time.time() - t < 240: QCoreApplication.processEvents(); time.sleep(.05)
        R["mpi_seconds"] = round(time.time() - t); R["mpi_version"] = (h / "bin/vs3dt").exists(); w = sys.modules["vs3dt_wizard"]; R["wizard_from"] = str(Path(w.__file__).parent); R["window"] = w.GUIDE is not None and w.GUIDE.hub.isVisible()
        QApplication.processEvents(); iface.mainWindow().grab().save(OUT + ".png"); w.GUIDE.hub.grab().save(OUT + "_hub.png")
        nb = h / "VS3DT_QGIS_Workflow.ipynb"; nb.write_text(nb.read_text() + " "); (h / "runs/mine").mkdir(exist_ok=True); (h / "runs/mine/model.inp").write_text("x"); (h / "tools/vs3dt_start.py").unlink()
        s = h / ".vs3dt_plugin.json"; p.home(); R["kept_edit"] = [x.name for x in h.glob("*yours*")]; R["model_untouched"] = (h / "runs/mine/model.inp").read_text() == "x"; R["repaired"] = (h / "tools/vs3dt_start.py").exists()
        p.home(); R["no_second_copy"] = len(list(h.glob("*yours*"))) == 1
        qgis.utils.unloadPlugin("vs3dt"); R["unloaded"] = "vs3dt" not in plugins
    except Exception: R["error"] = traceback.format_exc()
    Path(OUT + ".json").write_text(json.dumps(R, indent=1)); sys.stdout.flush(); os._exit(0)
go()
