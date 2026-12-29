"""Menu and toolbar of VS3DT in QGIS.

The plugin holds a copy of the program (folder "program"). At the first start it is copied to a folder of the user, by default
VS3DT in the home folder, which also holds the models. So an update or removal of the plugin never touches a model.
"""

import hashlib
import importlib.util
import json
import os
import platform
import shutil
import stat
import subprocess  # nosec B404 - runs the compiler and the VS3DT program only
import sys
from pathlib import Path

from qgis.core import Qgis, QgsApplication, QgsMessageLog, QgsSettings, QgsTask
from qgis.PyQt.QtCore import QUrl
from qgis.PyQt.QtGui import QDesktopServices, QIcon
from qgis.PyQt.QtWidgets import QAction, QFileDialog, QMessageBox

HERE = Path(__file__).resolve().parent
PAYLOAD = HERE / "program"
STAMP = ".vs3dt_plugin.json"
MARK = ".compiled_from"
NOTEBOOK = "VS3DT_QGIS_Workflow.ipynb"
MANUAL = "doc/VS3DT_Users_Manual.pdf"
SETTING = "vs3dt/home"
WIN = platform.system() == "Windows"
EXE = ".exe" if WIN else ""
SOURCES = ["vs3dt_par.F90"] + [
    f"vs3dt_{n}.f90" for n in ("data", "soil", "vor", "linsol", "input", "surf", "flow", "tran", "qual", "out", "main")
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def is_ours(folder):
    return (Path(folder) / STAMP).exists()


def has_program_files(folder):
    return (Path(folder) / "tools" / "vs3dt_tools.py").exists()


def install(home, payload=PAYLOAD):
    """Copy the program to the folder of the user, or bring it up to date. Models in runs/ are never touched.

    A file that the user has changed is kept beside the new one, with "(yours)" in its name. Returns the names of such files."""
    home, payload = Path(home), Path(payload)
    home.mkdir(parents=True, exist_ok=True)
    stamp = home / STAMP
    old = json.loads(stamp.read_text()) if stamp.exists() else {}
    new, kept = {}, []
    for f in sorted(payload.rglob("*")):
        if not f.is_file() or "__pycache__" in f.parts:
            continue
        rel = f.relative_to(payload).as_posix()
        new[rel] = digest(f)
        to = home / rel
        if to.exists():
            now = digest(to)
            if now == new[rel]:
                continue
            if now != old.get(rel):
                k = to.with_name(f"{to.stem} (yours){to.suffix}")
                n = 2
                while k.exists():
                    k = to.with_name(f"{to.stem} (yours {n}){to.suffix}")
                    n += 1
                to.rename(k)
                kept.append(k.name)
        to.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f, to)
    if any(old.get(k) != h for k, h in new.items() if k.startswith("src/")):
        for name in ("vs3dt", "vs3dt_serial"):  # a program compiled from older source
            p = home / "bin" / (name + EXE)
            if p.exists() and old and digest(p) != new.get(f"bin/{name}{EXE}"):
                p.unlink()
    for rel in new:
        if rel.startswith("bin/"):
            p = home / rel
            p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    (home / "runs").mkdir(exist_ok=True)
    stamp.write_text(json.dumps(new, indent=1))
    return kept


def starts_with_mpi(home, mpi):
    """Starts bin/vs3dt_new with the mpirun beside this mpif90. Returns "" or what went wrong. The work is done by tools/vs3dt_laptop.py."""
    spec = importlib.util.spec_from_file_location("vs3dt_laptop_check", home / "tools" / "vs3dt_laptop.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.starts(home / "bin" / "vs3dt_new", Path(mpi).parent)


def works(program):
    """True when the program starts on this computer (without input it prints how to use it)."""
    try:
        env = clean()
        if (Path(program).parent / "lib").is_dir():
            env["DYLD_LIBRARY_PATH"] = str(Path(program).parent / "lib")
        r = subprocess.run([str(program)], capture_output=True, text=True, timeout=30, env=env)  # nosec B603
        return "vs3dt" in (r.stdout + r.stderr).lower() and "dyld" not in r.stderr
    except (OSError, subprocess.SubprocessError):
        return False


def clean():
    """Environment without the libraries of QGIS, which other programs must not load."""
    return {k: v for k, v in os.environ.items() if not k.startswith(("DYLD_", "PYTHON", "LD_LIBRARY"))}


def find(name):
    for d in ("/opt/homebrew/bin", "/usr/local/bin", "/opt/local/bin"):
        if os.access(f"{d}/{name}", os.X_OK):
            return f"{d}/{name}"
    return shutil.which(name)


def source_digest(home):
    return hashlib.sha256("".join(digest(Path(home) / "src" / n) for n in SOURCES).encode()).hexdigest()


def to_compile(home, payload=PAYLOAD):
    """What to compile although a program is there: "mpi", "all" or None. The version with MPI is several times faster on large models."""
    home = Path(home)
    if WIN or not is_ours(home) or find("gfortran") is None:
        return None
    mark = home / "bin" / MARK
    current = mark.exists() and mark.read_text() == source_digest(home)
    ready_made = (Path(payload) / "bin" / ("vs3dt_serial" + EXE)).exists()
    if find("mpif90") and not (current and (home / "bin" / "vs3dt").exists()):
        return "mpi" if ready_made else "all"
    return None if current or ready_made else "all"


def compile_program(home, only_mpi=False):
    """Compile the Fortran source: with MPI when mpif90 is there, and the version with threads. Returns a report."""
    home, done = Path(home), []
    env = clean()
    if platform.system() == "Darwin":
        r = subprocess.run(["/usr/bin/xcrun", "--show-sdk-path"], capture_output=True, text=True, env=env)  # nosec B603
        if r.returncode == 0:
            env["SDKROOT"] = r.stdout.strip()
        env["PATH"] = "/opt/homebrew/bin:/usr/local/bin:" + env.get("PATH", "/usr/bin:/bin")
    fc = find("gfortran")
    if fc is None:
        raise RuntimeError("The Fortran compiler gfortran was not found on this computer.")
    chip = "-mcpu=native" if platform.machine() == "arm64" else "-march=native"
    opts = ["-O3", chip, "-fopenmp", "-ffree-line-length-none", "-std=f2018"]
    src = [str(home / "src" / n) for n in SOURCES]
    (home / "bin").mkdir(exist_ok=True)
    jobs = [] if only_mpi else [(fc, "vs3dt_serial", ["-DNO_MPI"] + (["-static"] if WIN else []), "ser")]
    mpi = None if WIN else find("mpif90")
    if mpi:
        jobs.append((mpi, "vs3dt", [], "mpi"))
    for c, name, extra, folder in jobs:
        b = home / "build" / folder
        b.mkdir(parents=True, exist_ok=True)
        tmp = home / "bin" / (name + "_new" + EXE)
        cmd = [c, *opts, *extra, f"-J{b}", "-o", str(tmp), *src]
        r = subprocess.run(cmd, cwd=home, capture_output=True, text=True, env=env)  # nosec B603
        if r.returncode:
            if name == "vs3dt" and done:
                done.append("The version with MPI could not be compiled; the version with threads is used.")
                break
            raise RuntimeError(r.stderr[-1500:])
        why = starts_with_mpi(home, mpi) if name == "vs3dt" else ""
        if why:  # it compiled, but its Open MPI does not fit this computer
            tmp.unlink()
            if not done and not (home / "bin" / ("vs3dt_serial" + EXE)).exists():
                raise RuntimeError(why)
            done.append("The version with MPI does not start on this computer; the version with threads is used. " + why[:300])
            break
        os.replace(tmp, home / "bin" / (name + EXE))
        done.append(f"bin/{name}{EXE} is ready" + (" (MPI, several processes)" if name == "vs3dt" else " (threads)"))
    (home / "bin" / MARK).write_text(source_digest(home))
    return "\n".join(done)


class Vs3dtPlugin:
    def __init__(self, iface):
        self.iface = iface
        self.actions = []
        self.task = None
        self.tried = False

    # ---- QGIS calls these two
    def initGui(self):
        icon = QIcon(str(HERE / "icon.svg"))
        for text, tip, f, bar in (
            ("Guided setup of a watershed model", "Click an outlet, choose the data sources, and run VS3DT", self.guide, True),
            ("Open a finished run", "Show the maps of a complete run, also those that change with time", self.show_run, False),
            ("Move slices through a run", "Cross sections that you drag on a map, of any variable", self.slices, False),
            ("Open the notebook folder", "The folder with the notebook, the program and your models", self.folder, False),
            ("Users manual", "Open the users manual (PDF)", self.manual, False),
            ("Compile the VS3DT program", "Make the program from its Fortran source", self.compile, False),
            ("Choose the VS3DT folder ...", "Where the program and your models are kept", self.choose, False),
        ):
            a = QAction(icon, text, self.iface.mainWindow()) if bar else QAction(text, self.iface.mainWindow())
            a.setToolTip(f"VS3DT: {tip}")
            a.triggered.connect(lambda _=False, f=f: f())
            self.iface.addPluginToMenu("VS3DT", a)
            if bar:
                self.iface.addToolBarIcon(a)
            self.actions.append((a, bar))

    def unload(self):
        m = sys.modules.get("vs3dt_wizard")
        if m is not None and getattr(m, "GUIDE", None) is not None:
            m.GUIDE.close()
            m.GUIDE = None
        m = sys.modules.get("vs3dt_show")
        if m is not None and m.DIALOG is not None:
            m.DIALOG.close()
            m.DIALOG = None
        self.forget()
        for a, bar in self.actions:
            self.iface.removePluginMenu("VS3DT", a)
            if bar:
                self.iface.removeToolBarIcon(a)
        self.actions = []

    # ---- the folder of the user
    def home(self, ask=True):
        """Folder with the program and the models, brought up to date. None when the user cancels."""
        s = QgsSettings()
        h = s.value(SETTING, "", type=str)
        if not h or not Path(h).is_dir():
            if not ask:
                return None
            h = self.first_time()
            if h is None:
                return None
        h = Path(h)
        if is_ours(h) or not has_program_files(h):
            try:
                kept = install(h)
            except OSError as e:
                self.tell(f"VS3DT could not write to {h}: {e}", True)
                return None
            if kept:
                self.tell("VS3DT was updated. Files that you had changed are kept: " + ", ".join(kept))
        s.setValue(SETTING, str(h))
        return h

    def first_time(self):
        d = Path.home() / "VS3DT"
        b = QMessageBox(self.iface.mainWindow())
        b.setWindowTitle("VS3DT")
        b.setText(f"VS3DT keeps its program and your models in one folder, outside QGIS.\n\nUse {d}?")
        yes = b.addButton("Use this folder", QMessageBox.ButtonRole.AcceptRole)
        other = b.addButton("Choose another ...", QMessageBox.ButtonRole.ActionRole)
        b.addButton(QMessageBox.StandardButton.Cancel)
        b.exec()
        if b.clickedButton() is yes:
            return self.checked(d)
        return self.pick() if b.clickedButton() is other else None

    def pick(self):
        d = QFileDialog.getExistingDirectory(self.iface.mainWindow(), "Folder for VS3DT and its models", str(Path.home()))
        return self.checked(Path(d)) if d else None

    @staticmethod
    def checked(d):
        """The folder itself when it is new, empty or a VS3DT folder; otherwise a folder VS3DT inside it."""
        d = Path(d)
        if d.is_dir() and not (is_ours(d) or has_program_files(d)) and any(p.name != ".DS_Store" for p in d.iterdir()):
            return Vs3dtPlugin.checked(d / "VS3DT")
        return d

    def choose(self):
        h = self.pick()
        if h is not None:
            QgsSettings().setValue(SETTING, str(h))
            h.mkdir(parents=True, exist_ok=True)
            if self.home() is not None:
                self.forget()
                self.tell(f"VS3DT now uses {h}")

    # ---- the program
    def ready(self, home):
        return any(p.exists() and works(p) for p in (home / "bin" / (n + EXE) for n in ("vs3dt", "vs3dt_serial")))

    def compile(self, then=None, only_mpi=False, needed=True):
        """Compile in the background. When the program is not needed (another one is there), a failure is only noted."""
        home = self.home()
        if home is None or self.task is not None:
            return
        if find("gfortran") is None:
            how = {"Darwin": "In Terminal: brew install gcc (see https://brew.sh).", "Windows": "Install MSYS2 (https://www.msys2.org) and its package mingw-w64-ucrt-x86_64-gcc-fortran, and add its bin folder to PATH."}
            QMessageBox.information(self.iface.mainWindow(), "VS3DT", "VS3DT is compiled on your computer from its Fortran source. That needs the free compiler gfortran, once.\n\n" + how.get(platform.system(), "Install the package gfortran.") + "\n\nThen choose Plugins > VS3DT > Compile the VS3DT program.")
            return

        def done(error, report=None):
            self.task = None
            if error is not None:
                QgsMessageLog.logMessage(str(error), "VS3DT", Qgis.MessageLevel.Critical)
                if not needed:
                    self.tell("The faster version with MPI could not be compiled. The version with threads is used.")
                    if then is not None:
                        then()
                    return
                QMessageBox.warning(self.iface.mainWindow(), "VS3DT", f"The program could not be compiled.\n\n{str(error)[-900:]}")
                return
            self.tell(report.replace("\n", "; "))
            if then is not None:
                then()

        self.tell("Compiling VS3DT. This takes about a minute.")
        self.task = QgsTask.fromFunction("Compile VS3DT", lambda task: compile_program(home, only_mpi), on_finished=done)
        QgsApplication.taskManager().addTask(self.task)

    # ---- the menu
    def guide(self):
        home = self.home()
        if home is None:
            return
        if not self.ready(home):
            self.compile(then=self.guide)
            return
        what = None if self.tried else to_compile(home)
        if what:
            self.tried = True
            self.compile(then=self.guide, only_mpi=what == "mpi", needed=False)
            return
        self.wizard(home).start(self.iface)

    def wizard(self, home):
        tools = str(home / "tools")
        m = sys.modules.get("vs3dt_wizard")
        if m is None or str(Path(m.__file__).resolve().parent) != str(Path(tools).resolve()):
            self.forget()
            sys.path.insert(0, tools)
        import vs3dt_wizard

        return vs3dt_wizard

    def slices(self):
        self.show_run("Slices")

    def show_run(self, tab=None):
        """The maps of a finished run: needs no program and no setup."""
        home = self.home()
        if home is None:
            return
        self.wizard(home)
        import vs3dt_show

        vs3dt_show.window(self.iface, home / "runs", tab)

    @staticmethod
    def forget():
        """Drop the modules of another VS3DT folder."""
        for n in [n for n in sys.modules if n.startswith("vs3dt_") and n != __package__]:
            del sys.modules[n]
        sys.path[:] = [p for p in sys.path if not (Path(p) / "vs3dt_tools.py").exists()]

    def folder(self):
        home = self.home()
        if home is not None:
            self.tell(f"The notebook is {NOTEBOOK} in {home}. Open it with the QGIS plugin Notebook, or with Jupyter.")
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(home)))

    def manual(self):
        home = self.home()
        if home is None:
            return
        if (home / MANUAL).exists():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(home / MANUAL)))
        else:
            self.tell("This package holds no manual: see the home page of the plugin.", True)

    def tell(self, text, bad=False):
        self.iface.messageBar().pushMessage("VS3DT", text, Qgis.MessageLevel.Warning if bad else Qgis.MessageLevel.Info, 12)
