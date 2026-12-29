"""Guided setup of a VS3DT model inside QGIS: a map of the United States, and floating windows to choose the outlet and the sources of the data.

Start it with VS3DT_Start.command, or from the Python console of an open QGIS:
    import sys; sys.path.insert(0, "/path/to/VS3DT/tools"); import vs3dt_wizard; vs3dt_wizard.start(iface)
Nothing is installed in QGIS. Works with Qt 5 and Qt 6. The choices go to runs/<name>/setup.json, which the notebook reads (SETUP = "<name>").
"""
import collections, json, math, os, shutil, sys, threading, time, traceback
from pathlib import Path
import numpy as np
from qgis.PyQt.QtCore import QDate, QEventLoop, QObject, Qt, QTimer
from qgis.PyQt.QtGui import QColor
from qgis.PyQt.QtWidgets import (QAbstractItemView, QButtonGroup, QCheckBox, QComboBox, QDateEdit, QDialog, QDoubleSpinBox, QFileDialog, QFormLayout, QGridLayout, QHBoxLayout, QHeaderView,
                                 QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QRadioButton, QSpinBox, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)
from qgis.core import (Qgis, QgsCategorizedSymbolRenderer, QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsFillSymbol, QgsGeometry, QgsLineSymbol, QgsMarkerSymbol, QgsPointXY, QgsProject,
                       QgsRasterLayer, QgsRectangle, QgsRendererCategory, QgsVectorLayer)
from qgis.gui import QgsMapToolEmitPoint, QgsVertexMarker
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
import vs3dt_layers as vl, vs3dt_names as vn, vs3dt_sources as vs, vs3dt_watershed as ww
from vs3dt_stop import Stopped, Token, pool, token as mine, use

ROOT = HERE.parent
TOPO = "type=xyz&url=https://basemap.nationalmap.gov/arcgis/rest/services/USGSTopo/MapServer/tile/%7Bz%7D/%7By%7D/%7Bx%7D&zmax=16&zmin=0&http-header:referer="
US = (-13900000, 2800000, -7400000, 6400000)                 # Web Mercator
COLORS = ("#e8c37a", "#8fb9d9", "#b7d391", "#d99a8b", "#b9a3d0", "#f0dd8c", "#8fcabb", "#d5b08c", "#c9c9c9", "#e3a9c4", "#a5c0a0", "#9aa5d6")
GUIDE = None                                                    # keeps the windows alive

def start(iface, new_project=True):
    """Open the start map and the windows."""
    global GUIDE
    if GUIDE is not None: GUIDE.close()
    p = QgsProject.instance()
    if new_project:
        if p.isDirty() and p.mapLayers() and QMessageBox.question(iface.mainWindow(), "VS3DT", "Start a new map? Changes to the open project that you have not saved will be lost.\n\nChoose No to add the map to the open project.") != QMessageBox.StandardButton.Yes: new_project = False
        else: p.clear()
    GUIDE = Guide(iface); GUIDE.basemap(new_project); GUIDE.hub.show(); GUIDE.open("outlet"); return GUIDE

def label(text, bold=False):
    w = QLabel(text); w.setWordWrap(True); w.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction); w.setOpenExternalLinks(True)
    if bold: f = w.font(); f.setBold(True); w.setFont(f)
    return w
def button(text, f, default=False): b = QPushButton(text); b.clicked.connect(lambda *_: f()); b.setDefault(default); b.setAutoDefault(default); return b
def spin(v, lo, hi, step=1., dec=2, unit=""):
    w = QDoubleSpinBox() if dec else QSpinBox(); w.setRange(lo, hi); w.setSingleStep(step if dec else int(step)); w.setSuffix(f" {unit}" if unit else "")
    if dec: w.setDecimals(dec)
    w.setValue(v if dec else int(v)); return w

class Table(QTableWidget):
    """Rows of dicts. Columns: (key, title, may be edited)."""
    def __init__(self, columns, rows=(), pick=False):
        super().__init__(0, len(columns)); self.columns, self.rows = columns, []; self.setHorizontalHeaderLabels([c[1] for c in columns]); self.verticalHeader().setVisible(False); self.setAlternatingRowColors(True)
        self.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows if pick else QAbstractItemView.SelectionBehavior.SelectItems); self.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        if pick: self.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.fill(rows)
    def fill(self, rows):
        self.rows = [dict(r) for r in rows]; self.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            for j, (k, _, edit) in enumerate(self.columns):
                v = r.get(k); t = "" if v is None else f"{v:.4g}" if isinstance(v, float) else str(v); w = QTableWidgetItem(t); w.setToolTip(t)
                if not edit: w.setFlags(w.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.setItem(i, j, w)
        self.resizeColumnsToContents()
        for j in range(self.columnCount()): self.setColumnWidth(j, min(self.columnWidth(j), 260))
        self.horizontalHeader().setSectionResizeMode(self.columnCount() - 1, QHeaderView.ResizeMode.Stretch); self.setMinimumHeight(min(320, 60 + 26 * max(2, len(self.rows))))
    def values(self):
        """The rows with what was typed. Raises ValueError with the place of a wrong number."""
        out = [dict(r) for r in self.rows]
        for i, r in enumerate(out):
            for j, (k, title, edit) in enumerate(self.columns):
                if not edit: continue
                if edit == "text": r[k] = self.item(i, j).text().strip(); continue
                t = self.item(i, j).text().strip()
                if isinstance(r.get(k), float) and t == f"{r[k]:.4g}": continue
                try: r[k] = float(t)
                except ValueError: raise ValueError(f"'{t}' in the column '{title}' is not a number") from None
        return out
    def chosen(self): i = self.currentRow(); return self.rows[i] if 0 <= i < len(self.rows) else None

class Work(QWidget):
    """What is going on, for how long, and a button to stop it."""
    def __init__(self, g):
        super().__init__(); r = QHBoxLayout(self); r.setContentsMargins(12, 0, 12, 10); self.what = QLabel(""); self.what.setMinimumWidth(260); self.what.setMinimumHeight(2 * self.what.fontMetrics().lineSpacing() + 4); self.bar = QProgressBar(); self.bar.setRange(0, 0); self.bar.setMaximumWidth(120); self.stop = QPushButton("Stop"); self.stop.setAutoDefault(False); self.stop.clicked.connect(lambda *_: g.stop()); r.addWidget(self.what, 1); r.addWidget(self.bar); r.addWidget(self.stop); self.hide()

class Window(QDialog):
    """A floating window. It stays above QGIS and leaves the map free to use."""
    title = ""; about = ""
    def __init__(self, guide):
        super().__init__(guide.iface.mainWindow(), Qt.WindowType.Tool); self.g = guide; self.s = guide.state; self.setWindowTitle("VS3DT: " + self.title); outer = QVBoxLayout(self); outer.setContentsMargins(0, 0, 0, 0); self.body = QWidget(); outer.addWidget(self.body); self.work = Work(guide); outer.addWidget(self.work); self.box = QVBoxLayout(self.body); self.box.setSpacing(8); self.setMinimumWidth(460)
        if self.about: self.box.addWidget(label(self.about))
        self.build(); self.note = label(""); self.box.addWidget(self.note); self.foot = QHBoxLayout(); self.foot.addStretch(1); self.box.addLayout(self.foot); self.actions(); self.resize(self.sizeHint())
    def build(self): pass
    def actions(self): pass
    def lock(self, on):
        """During a job only the Stop button answers."""
        self.body.setEnabled(not on); self.work.setVisible(on); L = self.layout(); L.activate(); self.resize(self.width(), max(self.height(), L.totalHeightForWidth(self.width()) if L.hasHeightForWidth() else L.sizeHint().height()))
    def reject(self):                                       # Esc or the close button: during a job they stop it, and the window stays
        if self.g.working and self.work.isVisible(): self.g.stop()
        else: super().reject()
    def closeEvent(self, e):
        if self.g.working and self.work.isVisible(): self.g.stop(); e.ignore()
        else: super().closeEvent(e)
    def add(self, *w):
        r = QHBoxLayout(); [r.addWidget(q) if isinstance(q, QWidget) else r.addStretch(1) for q in w]; self.box.addLayout(r); return r
    def radios(self, choices, chosen, off=()):
        """Radio buttons with a line of explanation: [(key, name, note), ...]."""
        self.group = QButtonGroup(self); self.radio = {}
        for k, name, note in choices: b = QRadioButton(name); b.setChecked(k == chosen); b.setEnabled(k not in off); self.group.addButton(b); self.radio[k] = b; self.box.addWidget(b); n = label(note); n.setIndent(22); n.setStyleSheet("color: palette(mid);" if k in off else ""); self.box.addWidget(n)
    def chosen(self): return next((k for k, b in self.radio.items() if b.isChecked()), None)
    def job(self, text, f, *a, **k): return self.g.job(text, f, *a, **k)

class Outlet(Window):
    title = "1. Watershed outlet"; about = "Zoom in to your stream and click the point where the water leaves your area. The point moves to the largest stream within the distance below."
    def build(self):
        f = QFormLayout(); self.box.addLayout(f); self.lat, self.lon = QLineEdit(), QLineEdit(); f.addRow("Latitude", self.lat); f.addRow("Longitude", self.lon); self.snap = spin(self.s["snap_m"], 1, 2000, 10, 0, "m"); self.stream = spin(self.s["stream_km2"], .001, 50, .05, 3, "km²"); f.addRow("Move to a stream within", self.snap); f.addRow("A stream starts where this much land drains", self.stream)
        self.add(button("Click on the map", self.g.pick), button("Go to these numbers", self.go), None)
        if self.s["lonlat"]: self.put(*self.s["lonlat"])
        self.saved = QComboBox(); [self.saved.addItem(f"{n}: {t}", n) for n, t in vs.saved_models(ROOT / "runs")]
        if self.saved.count(): self.box.addWidget(label("<b>Or continue a model</b> whose data are loaded already. The steps that are done are skipped.")); self.saved.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon); self.saved.setMinimumContentsLength(24); r = QHBoxLayout(); r.addWidget(self.saved, 1); r.addWidget(button("Continue", lambda: self.g.resume(self.saved.currentData()))); self.box.addLayout(r)
    def actions(self): self.foot.addWidget(button("Next: elevation", self.done_, True))
    def put(self, lon, lat): self.lon.setText(f"{lon:.6f}"); self.lat.setText(f"{lat:.6f}")
    def read(self):
        try: lon, lat = float(self.lon.text()), float(self.lat.text())
        except ValueError: self.note.setText("Click a point on the map first, or type its latitude and longitude."); return None
        if not (-125.5 < lon < -66 and 24 < lat < 50): self.note.setText("The data sources cover the 48 adjoining states. Longitudes there are negative, about -125 to -67."); return None
        return lon, lat
    def go(self):
        q = self.read()
        if q: self.g.set_outlet(*q, zoom=True)
    def done_(self):
        q = self.read()
        if not q: return
        if q != self.s["lonlat"] or (self.snap.value(), self.stream.value()) != (self.s["snap_m"], self.s["stream_km2"]):
            if q != self.s["lonlat"]: self.s.update(adjacent=[], stream_name=None)
            if self.s["shed"] and q != self.s["lonlat"]: self.s["name"] = ""       # another place gets a folder of its own; the data of this one stay
            self.g.forget()
        self.s.update(lonlat=q, snap_m=float(self.snap.value()), stream_km2=float(self.stream.value())); self.g.mark(*q); self.g.next("outlet")

class Elevation(Window):
    title = "2. Elevation and watershed"; about = "The models are in order, best first: the finest one that covers the whole area. A 10 m model first finds how far the watershed reaches."
    def build(self):
        self.table = Table([("name", "Elevation model", False), ("res", "Cell, m", False), ("percent", "Covers, %", False), ("detail", "Surveys, newest first", False)], pick=True); self.box.addWidget(self.table); self.setMinimumWidth(680)
        self.extra = QWidget(); f = QFormLayout(self.extra); f.setContentsMargins(0, 4, 0, 0); self.stream = QLineEdit(); self.stream.setPlaceholderText("no official name: type your own"); self.stream.editingFinished.connect(self.own_name); f.addRow("Stream at the outlet", self.stream); r = QHBoxLayout(); self.plus = button("Add an adjacent watershed", lambda: None); self.plus.setCheckable(True); self.plus.toggled.connect(self.adding); self.minus = button("Remove the last one", self.remove); r.addWidget(self.plus); r.addWidget(self.minus); r.addStretch(1); f.addRow("Area", r); self.box.addWidget(self.extra); self.filled()
    def filled(self):
        """The name and the buttons that belong to a watershed that is there."""
        w = self.s["shed"]; self.extra.setVisible(bool(w)); self.minus.setEnabled(bool(self.s["adjacent"])); self.stream.setText((w.get("outlet_names") or [""])[0] if w else "")
    def adding(self, on):
        if on: self.g.catch = self.add_one; self.g.pick(); self.note.setText("Click on the map where the neighbouring stream leaves its watershed. The point moves to the largest stream near it. The two watersheds must share a divide.")
        else: self.g.catch = None; self.g.unpick()
    def add_one(self, lon, lat): self.plus.setChecked(False); self.make([*self.s["adjacent"], [round(lon, 6), round(lat, 6)]])
    def remove(self): self.make(self.s["adjacent"][:-1])
    def own_name(self):
        """Your name for the stream, or the official one again when the field is emptied."""
        w, t = self.s["shed"], self.stream.text().strip()
        if not w or self.g.working or t == (w.get("outlet_names") or [""])[0]: return
        self.s["stream_name"] = t if t and t != w.get("official") else None; self.names(w); self.filled(); self.g.show_watershed(w, zoom=False); self.g.done("elevation", self.line(w))
    def names(self, w):
        """The names of the streams, on the watershed and in its map layers."""
        d = self.g.folder() / "data"; r = self.job("Looking up the names of the streams", vn.name, w, w["crs"], d / "stream_names.json", self.s["stream_name"], quiet=True)
        if r is None: vn.put(w, {}, w["crs"], self.s["stream_name"])
        self.g.drop("Outlet", "Streams", "Watershed boundary"); ww.save_layers(d / "watershed.gpkg", w, w["crs"])
    @staticmethod
    def line(w): return (f"{w['stream']}, " if w.get("stream") else "") + f"{w['area_km2']:.2f} km², {w['dem_source']}"
    def closeEvent(self, e): self.g.catch = None; super().closeEvent(e)
    def actions(self): self.foot.addWidget(button("Build the watershed", self.make, True)); self.next = button("Next: soils", lambda: self.g.next("elevation")); self.next.setEnabled(bool(self.s["shed"])); self.foot.addWidget(self.next)
    def showEvent(self, e):
        super().showEvent(e); w = self.s["shed"]
        if w: self.note.setText(self.note.text() or f"The watershed is loaded already: <b>{(w['stream'] + ', ') if w.get('stream') else ''}{w['area_km2']:.2f} km²</b>, from {w['dem_source']}. Press Next, or build it again.")
        elif not self.table.rows: QTimer.singleShot(0, self.find)
    def find(self):
        lon, lat = self.s["lonlat"]; r = self.job("Looking for elevation models", vs.dem_sources, (lon - .03, lat - .025, lon + .03, lat + .025))
        if r is not None: self.table.fill([dict(q, percent=round(100 * q["cover"])) for q in r]); self.table.selectRow(0)
    def make(self, adjacent=None):
        if not self.table.rows: self.find()
        q = self.table.chosen()
        if q is None: return self.note.setText("Choose an elevation model first.")
        old = self.s["shed"] if adjacent is not None else None; more = self.s["adjacent"] if adjacent is None else adjacent; folder = self.g.folder(); w = self.job("Building the watershed" if adjacent is None else "Building the area again with its watersheds", vs.find_watershed, *self.s["lonlat"], q["key"], self.s["stream_km2"], self.s["snap_m"], folder=folder / "data", more=more, shed=old if old and len(more) > len(self.s["adjacent"]) else None)
        if w is None: return
        self.g.forget(); self.s.update(shed=w, dem=w["dem"], dem_source=w["dem_source"], adjacent=[list(p) for p in more]); self.names(w); self.g.show_watershed(w); self.filled(); n = None if more else self.job("Comparing with the USGS basin", vs.nldi_check, *self.s["lonlat"], w); k = len(w["outlets"]); t = (f"<b>{w['stream']}</b>: " if w["stream"] else "") + f"<b>{w['area_km2']:.2f} km²</b> with {sum(l.length for l in w['streams']) / 1000:.1f} km of streams, from {w['dem_source']} on {w['dem_cell']:g} m cells. The outlet moved {w['moved_m']:.0f} m to the stream."
        if k > 1: t += f"<br>The area has {k} watersheds: " + ", ".join(f"{q or 'without a name'} {(w['basin'] == i + 1).sum() * (w['x'][1] - w['x'][0]) ** 2 / 1e6:.2f} km²" for i, q in enumerate(w["outlet_names"])) + ". Each keeps its own outlet and gets its own hydrograph."
        if k <= len(more): t += "<br>One of the points lies downstream of another, so its watershed holds the other one." if k < len(more) + 1 else ""
        if w.get("no_answer"): t += "<br>The USGS service with the names of the streams did not answer."
        if n: t += f"<br>The USGS basin of the same river reach has {n['area_km2']:.2f} km², and {100 * n['overlap']:.0f} % of the two areas is shared. That basin ends at the lower end of the reach, so a difference is normal unless your point is there."
        if w["touches_edge"]: t += "<br><b>The watershed reaches the edge of the elevation model.</b>"
        self.note.setText(t + "<br>Check the map. To change the watershed, move the outlet or change its distances in window 1."); self.next.setEnabled(True); self.g.done("elevation", self.line(w))

class Soils(Window):
    title = "3. Soils, 0 to 2 m"; about = "POLARIS is the starting choice. Compare the sources to see how far they agree in your watershed."
    def build(self): self.radios(vs.SOILS, self.s["soils"]); self.table = Table([("name", "Median of the watershed", False), ("k1", "K, top 0.3 m, m/day", False), ("k2", "K, 1-2 m, m/day", False), ("por", "Porosity, 1-2 m", False), ("alpha", "Alpha, 1-2 m, 1/m", False), ("n", "n, 1-2 m", False)]); self.table.hide(); self.box.addWidget(self.table)
    def actions(self): self.foot.addWidget(button("Compare the sources", self.compare)); self.foot.addWidget(button("Next: geology", self.done_, True))
    def compare(self):
        w = self.s["shed"]; b = w["boundary"].bounds; import vs3dt_tools as v
        def one(k):
            try: raw = vs.soils(k, b, w["crs"], (40, 40), log=lambda *a: None)
            except Exception as e: return str(e)
            p = v.polaris_layers(raw, [.3, .7, 1.]); return {q: np.median(a, axis=(1, 2)) for q, a in p.items()}
        def every():
            with pool(3) as ex: return list(ex.map(one, [q[0] for q in vs.SOILS]))
        r = self.job("Reading three soil maps", every)
        if r is None: return
        rows = [dict(name=q[1]) if isinstance(p, str) else dict(name=q[1], k1=float(p["ksat"][0]), k2=float(p["ksat"][2]), por=float(p["por"][2]), alpha=float(p["alpha"][2]), n=float(p["n"][2])) for q, p in zip(vs.SOILS, r)]; self.table.fill(rows); self.table.show(); self.note.setText("<br>".join(p for p in r if isinstance(p, str))); self.setMinimumWidth(760)
    def done_(self): self.s["soils"] = self.chosen(); self.g.done("soils", dict((q[0], q[1]) for q in vs.SOILS)[self.s["soils"]]); self.g.next("soils")

class Geology(Window):
    title = "4. Geologic units below the soil"
    about = "Read the units, then change any value that you know better: double-click a number. The first values are published averages for a type of rock. At one place the true conductivity can differ from them 10 to 100 times, so local tests should replace them."
    def build(self):
        self.setMinimumWidth(1120); lon, lat = self.s["lonlat"]; ok = vs.has_framework(lon, lat); old = self.s["geology"]; self.radios(vs.GEOLOGY, old["source"] if old else "framework" if ok else "sgmc", () if ok else ("framework",)); f = QFormLayout(); self.box.addLayout(f); self.depth = spin(self.s["soil_depth_m"], .1, 30, .5, 1, "m"); f.addRow("The soil values reach down to (over hard rock: to bedrock)", self.depth)
        self.table = Table([("name", "Unit", False), ("rocks", "Main rocks", False), ("top_m", "Top, m", False), ("k_m_day", "K, m/day", True), ("k_low", "K, low", False), ("k_high", "K, high", False), ("kz_ratio", "Kz/Kx", True), ("porosity", "Porosity", True), ("residual", "Residual", True), ("ss_1_m", "Ss, 1/m", True), ("alpha_1_m", "Alpha, 1/m", True), ("n", "n", True), ("source", "Source", False)], old["rows"] if old and old.get("rows") else ()); self.box.addWidget(self.table)
        self.column = QPlainTextEdit(); self.column.setReadOnly(True); self.column.setMaximumHeight(120); self.column.setPlaceholderText("The regional sequence of units below the watershed appears here"); self.box.addWidget(self.column); self.read_ = old
    def actions(self): self.foot.addWidget(button("Read the units", self.read)); self.foot.addWidget(button("Next: weather", self.done_, True))
    def read(self):
        k = self.chosen(); w = self.s["shed"]
        if k == "none": self.read_ = None; self.table.fill([]); return True
        r = self.job("Reading geologic units", vs.geology, k, w["bounds"], w["crs"], self.g.folder() / "data" / "geology")
        if r is None: return False
        self.read_ = r; self.table.fill(r["rows"]); self.g.show_geology(r); lon, lat = self.s["lonlat"]
        try: c = self.job("Reading the regional column", vs.geologic_column, lon, lat, quiet=True) or []
        except Exception: c = []
        t = [f"{u['name']}: {u['rocks']}; {u['min_m']} to {u['max_m']} m thick; {u['age']}" for u in c[:14]]; self.column.setPlainText("Regional sequence, youngest first (Macrostrat, CC-BY 4.0). It stands for a large region:\n" + "\n".join(t) if t else ""); self.note.setText({"framework": "Tops are elevations at the middle of the area. Conductivity comes from the calibrated model of USGS Professional Paper 1773, on cells of 2 miles.", "sgmc": "The map shows the units at the surface; below the soil each one is taken to reach the base of the model. Low and high K are one standard deviation from the mean.", "macrostrat": "The map shows the units at the surface; below the soil each one is taken to reach the base of the model."}[k]); return True
    def done_(self):
        k = self.chosen()
        if k != "none" and (self.read_ is None or self.read_["source"] != k) and not self.read(): return
        if k == "none": self.s["geology"] = None; t = "no geology"
        else:
            try: rows = self.table.values(); vs.write_table(self.read_["table"], rows); a = {q: np.full((1,), z) for q, z in (("ksat", 1.), ("por", .4), ("thr", .05), ("alpha", 1.), ("n", 2.))}; [vs.apply_geology({q: z.copy() for q, z in a.items()}, {r["unit"]: np.ones(1)}, self.read_["table"], 1., 0.) for r in rows]
            except ValueError as e: return self.note.setText(f"<b>{e}</b>")
            self.s["geology"] = dict(self.read_, rows=rows); t = f"{len(rows)} units, {dict((q[0], q[1]) for q in vs.GEOLOGY)[k]}"
        self.s["soil_depth_m"] = float(self.depth.value()); self.g.done("geology", t); self.g.next("geology")

class Weather(Window):
    title = "5. Dates and weather"; about = "Choose the first day, and the duration or the last day. Then compare the rain sources with nearby gauges: the best match is chosen for you."
    def build(self):
        self.setMinimumWidth(760); f = QGridLayout(); self.box.addLayout(f); d = QDate.currentDate(); y = d.year() - 1; c = self.s["dates"]; self.a = QDateEdit(QDate.fromString(c[0], "yyyy-MM-dd") if c else QDate(y, 1, 1)); self.b = QDateEdit(QDate.fromString(c[1], "yyyy-MM-dd") if c else QDate(y, 12, 31)); self.n = spin(self.a.date().daysTo(self.b.date()) + 1, 1, 20000, 1, 0, "days")
        for w in (self.a, self.b): w.setCalendarPopup(True); w.setDisplayFormat("yyyy-MM-dd"); w.setDateRange(QDate(1979, 1, 2), d.addDays(-1))
        self.by_days, self.by_end = QRadioButton("Duration"), QRadioButton("Last day"); self.by_days.setChecked(True); g = QButtonGroup(self); g.addButton(self.by_days); g.addButton(self.by_end); self.group2 = g
        f.addWidget(QLabel("First day"), 0, 0); f.addWidget(self.a, 0, 1); f.addWidget(self.by_days, 1, 0); f.addWidget(self.n, 1, 1); f.addWidget(self.by_end, 2, 0); f.addWidget(self.b, 2, 1); f.setColumnStretch(2, 1); self.busy = False
        self.a.dateChanged.connect(lambda *_: self.sync()); self.n.valueChanged.connect(lambda *_: self.sync()); self.b.dateChanged.connect(lambda *_: self.sync()); self.by_days.toggled.connect(lambda *_: self.sync())
        self.table = Table([("name", "Rain", False), ("total", "Total, mm", False), ("ratio", "Total / gauges", False), ("r", "Daily correlation", False), ("note", "Notes", False)], pick=True); self.box.addWidget(self.table); self.got = None
        q = QFormLayout(); self.box.addLayout(q); self.eto = QComboBox(); [self.eto.addItem(f"{x[1]}: {x[2]}", x[0]) for x in vs.ETO]; q.addRow("Reference evapotranspiration", self.eto); self.loaded = c = self.s["climate"]; n = self.eto.findData(c["eto"]) if c else -1; self.eto.setCurrentIndex(max(n, 0)); self.eto.activated.connect(lambda *_: setattr(self, "loaded", None)); self.warm = spin(self.s["spinup_days"], 0, 20000, 100, 0, "days"); q.addRow("Warm-up on the average weather of the year before", self.warm); self.sync()
    def actions(self): self.foot.addWidget(button("Use my own file ...", self.own)); self.foot.addWidget(button("Compare with gauges", self.compare)); self.foot.addWidget(button("Next: vegetation", self.done_, True))
    def showEvent(self, e):
        super().showEvent(e); c = self.loaded
        if c and not self.note.text(): self.note.setText(f"The weather is loaded already: {c['start']} to {c['end']}, rain {c['rain_mm']:.0f} mm, reference evapotranspiration {c['eto_mm']:.0f} mm. Press Next to use it, or change the dates or the source.")
    def sync(self):
        if self.busy: return
        self.busy = True; self.n.setEnabled(self.by_days.isChecked()); self.b.setEnabled(self.by_end.isChecked())
        if self.by_days.isChecked(): self.b.setDate(self.a.date().addDays(int(self.n.value()) - 1)); self.n.setValue(self.a.date().daysTo(self.b.date()) + 1)
        else:
            if self.b.date() < self.a.date(): self.b.setDate(self.a.date())
            self.n.setValue(self.a.date().daysTo(self.b.date()) + 1)
        self.busy = False
        if self.got and self.got[0] != self.dates(): self.got = None; self.table.fill([]); self.note.setText("The dates have changed: compare the sources again.")
    def dates(self): return self.a.date().toString("yyyy-MM-dd"), self.b.date().toString("yyyy-MM-dd")
    def place(self): w = self.s["shed"]; p = w["boundary"].representative_point(); return tuple(map(float, vs.transform([(p.x, p.y)], w["crs"], 4326)[0]))
    def compare(self):
        d = self.dates(); r = self.job("Comparing rain sources with gauges", vs.compare_rain, *self.place(), *d)
        if r is None: return False
        if not r["data"]: self.table.fill(r["rows"]); self.note.setText("No source has data for all of these days. The notes say why."); return False
        self.got = (d, r); self.table.fill(r["rows"]); self.table.selectRow(0); G = r["gauges"]
        self.note.setText("Gauges, with their distance and total: " + "; ".join(f"{g['name'].title()} ({g['km']:.0f} km, {np.nansum(g['rain']):.0f} mm)" for g in G) + ". The first row has the smallest error of the total and the best daily match. PRISM and Daymet also use such gauges, so this is no independent test." if G else "No gauge within 40 km has data for these days, so the sources are in their usual order.")
        return True
    def own(self):
        f, _ = QFileDialog.getOpenFileName(self, "Daily weather: date, rain_mm, eto_mm", str(ROOT), "CSV (*.csv)")
        if not f: return
        try: c = vs.read_climate(f)
        except (ValueError, OSError) as e: return self.note.setText(f"<b>{e}</b>")
        p = self.g.folder() / "data/climate/climate.csv"; p.parent.mkdir(parents=True, exist_ok=True)
        if Path(f).resolve() != p.resolve(): shutil.copy(f, p)
        self.finish(dict(file=str(p), hourly=None, rain="your file", eto="your file", start=str(c["date"][0]), end=str(c["date"][-1]), rain_mm=float(c["rain"].sum()), eto_mm=float(c["eto"].sum())))
    def done_(self):
        c = self.loaded
        if c and self.got is None and self.dates() == (c["start"], c["end"]) and Path(c["file"]).exists(): return self.finish(c)
        if self.got is None and not self.compare(): return
        k = self.table.chosen() or self.table.rows[0]
        if k.get("total") is None: return self.note.setText(f"<b>{k['name']} has no data for these days. Choose another row or other dates.</b>")
        c = self.job("Reading the weather", vs.climate, *self.place(), *self.dates(), k["key"], self.eto.currentData(), self.g.folder() / "data/climate", self.got[1]["data"])
        if c: self.finish(c)
    def finish(self, c): self.s.update(climate=c, dates=(c["start"], c["end"]), spinup_days=int(self.warm.value())); self.g.done("weather", f"{c['start']} to {c['end']}, {c['rain']}, rain {c['rain_mm']:.0f} mm"); self.g.next("weather")

class Vegetation(Window):
    title = "6. Vegetation and rooting depth"; about = "Rooting depths are the mean of the deepest roots observed for each type of plant (Fan and others, 2017). The crop factor and the plant cover split the reference evapotranspiration between plants and bare soil. Manning n is the roughness for water that runs over the land. Wet leaves hold some rain, which evaporates again. Double-click a number to change it."
    def build(self):
        self.setMinimumWidth(1120); old = self.s["vegetation"]; self.radios(vs.LANDCOVER, old["source"] if old else "nlcd"); self.read_ = old
        self.table = Table([("name", "Land cover", False), ("share_percent", "Area, %", False), ("plants", "Plants", False), ("root_depth_m", "Roots, m", True), ("plant_cover", "Plant cover, 0-1", True), ("crop_factor", "Crop factor", True), ("winter_share", "Winter share, 0-1", True), ("manning_n", "Manning n", True), ("canopy_mm", "Leaves hold, mm", True), ("canopy_winter", "Share in winter", True)], old["rows"] if old else ()); self.box.addWidget(self.table)
        self.limit = QCheckBox("Roots stop at the shallowest restrictive layer of the soil survey (SSURGO)"); self.limit.setChecked(not old or bool(old.get("root_limit"))); self.limits = old.get("root_limit") if old else None; self.water = QCheckBox("Roots stop at the starting water table"); self.water.setChecked(self.s["roots_to_water"]); self.box.addWidget(self.limit); self.box.addWidget(self.water)
    def actions(self): self.foot.addWidget(button("Read the land cover", self.read)); self.foot.addWidget(button("Next: water quality", self.done_, True))
    def showEvent(self, e):
        super().showEvent(e)
        if self.read_ is None: QTimer.singleShot(0, self.read)
        elif not self.note.text(): self.note.setText(f"The land cover of {self.read_['year']} is loaded already" + (", and so are the restrictive layers" if self.limits else "") + ". Press Next to use them.")
    def read(self):
        w = self.s["shed"]; r = self.job("Reading land cover", vs.landcover, self.chosen(), w["bounds"], w["crs"], self.g.folder() / "data/vegetation", int(self.s["dates"][0][:4]))
        if r is None: return False
        r["rows"].sort(key=lambda q: -q["share_percent"]); self.read_ = r; self.table.fill(r["rows"]); self.note.setText(f"Land cover of {r['year']}. Areas are shares of the box around the watershed."); self.g.show_raster(r["map"], "Land cover"); return True
    def done_(self):
        if (self.read_ is None or self.read_["source"] != self.chosen()) and not self.read(): return
        w = self.s["shed"]; veg = {k: v for k, v in self.read_.items() if k != "root_limit"}
        try: veg["rows"] = self.table.values(); vs.write_table(veg["table"], veg["rows"]); vs.vegetation_maps(veg, w["bounds"], w["crs"], (50, 50)); vs.surface_maps(veg, w["bounds"], w["crs"], (50, 50))
        except ValueError as e: return self.note.setText(f"<b>{e}</b>")
        if self.limit.isChecked() and self.limits and Path(self.limits).exists(): veg["root_limit"] = self.limits
        elif self.limit.isChecked():
            f = self.job("Reading restrictive layers", vs.restrictive_layers, w["bounds"], w["crs"], self.g.folder() / "data/vegetation/root_limit.tif", w["boundary"])
            if f is None: self.limit.setChecked(False); return self.note.setText(("You stopped the restrictive layers" if self.g.token.stopped else "The restrictive layers could not be read") + ", so that option is now off. Press Next again to go on without it, or tick it to try again.")
            veg["root_limit"] = self.limits = f
        self.s.update(vegetation=veg, roots_to_water=self.water.isChecked()); self.g.done("vegetation", f"{dict((q[0], q[1]) for q in vs.LANDCOVER)[veg['source']]}, {veg['year']}"); self.g.next("vegetation")

class Quality(Window):
    title = "7. Water quality"; about = "Optional. Dissolved oxygen, nitrate, chloride and BOD move with the water through the soil, the groundwater and the streams, and react there. The numbers are starting values, not measurements: calibrate them with samples in step 9. Double-click a number to change it. A run takes about half as long again."
    CON = (("do", "Dissolved oxygen"), ("no3", "Nitrate (as nitrogen)"), ("cl", "Chloride"), ("bod", "BOD (ultimate, carbonaceous)"))
    IN = (("rain", "Rain"), ("start", "Groundwater at the start"), ("irrigation", "Irrigation"), ("effluent", "Treatment plants"))
    RATE = dict(k_bod_soil="Loss of BOD in the soil, per day", k_bod_water="Loss of BOD in streams, per day", v_settle="Settling of BOD in streams, m/day", k_denit_soil="Denitrification in the soil, per day", v_denit_water="Denitrification in streams, m/day", soil_o2="Oxygen use of the soil, mg/L of its water a day", sod="Oxygen use of the stream bed, g/m² a day", reaeration="Reaeration of streams, times O'Connor-Dobbins", kl_min="Smallest reaeration, m/day", k_air="Exchange of soil water with air, per day", k_o2="Oxygen at which use of it is halved, mg/L", k_inhibit="Oxygen at which denitrification is halved, mg/L", carbon_depth="Depth over which soil carbon falls off, m", carbon_deep="Share of it that stays at depth, 0-1", k_litter="Turnover of plants to litter, per day", k_mineral="Release of nitrogen from litter, per day")
    def build(self):
        import vs3dt_quality as wq
        from qgis.PyQt.QtWidgets import QTabWidget
        self.setMinimumWidth(620); old = self.s.get("quality"); q = wq.settings(old); self.on = QCheckBox("Calculate the water quality"); self.on.setChecked(bool(old)); self.box.addWidget(self.on); self.inner = QWidget(); self.box.addWidget(self.inner); b = QVBoxLayout(self.inner); b.setContentsMargins(0, 0, 0, 0); r = QHBoxLayout(); self.con = {}
        for k, t in self.CON: self.con[k] = QCheckBox(t); self.con[k].setChecked(k in q["constituents"]); r.addWidget(self.con[k])
        b.addLayout(r); tabs = QTabWidget(); b.addWidget(tabs); f = self.g.folder() / "data/quality/land_loads.csv"; have = {int(x["code"]): x for x in vs.read_table(f)} if f.exists() else {}
        self.conc = Table([("what", "Water, mg/L", False), ("do", "Oxygen", True), ("no3", "Nitrate-N", True), ("cl", "Chloride", True), ("bod", "BOD", True)], [dict(what=t, key=k, **{c: float(q[k].get(c, 0.)) for c in wq.KEYS}) for k, t in self.IN]); tabs.addTab(self.conc, "What comes in")
        self.load = Table([("name", "Land cover", False), ("share_percent", "Area, %", False), ("n_kg_ha_a", "Nitrogen, kg/ha a year", True), ("cl_kg_ha_a", "Chloride", True), ("bod_kg_ha_a", "BOD", True)], [have.get(x["code"], x) for x in wq.load_rows(self.s["vegetation"]["rows"])]); tabs.addTab(self.load, "What the land adds")
        self.rate = Table([("name", "Rate at 20 °C", False), ("value", "Value", True)], [dict(key=k, name=t, value=float({**wq.RATES, **q["rates"]}[k])) for k, t in self.RATE.items()]); tabs.addTab(self.rate, "Rates"); b.addWidget(label("Oxygen of -1 means saturated at the temperature of the water. In the area to which you give fertilizer in step 10, the fertilizer takes the place of the nitrogen and chloride that the land adds here."))
        self.portal = QCheckBox("Read samples from the Water Quality Portal (USGS, EPA and the states)"); self.portal.setChecked(q["samples"] == "portal"); b.addWidget(self.portal); self.file = q.get("own_file"); self.mine = label(""); r = QHBoxLayout(); r.addWidget(button("Add my own samples ...", self.own)); r.addWidget(self.mine, 1); b.addLayout(r); self.told(); self.on.toggled.connect(self.inner.setEnabled); self.inner.setEnabled(self.on.isChecked())
    def told(self): self.mine.setText(f"With {Path(self.file).name}" if self.file else "A CSV with date, station, lat, lon, constituent (do, no3, cl, bod or bod5) and mg_l")
    def actions(self): self.foot.addWidget(button("Next: model", self.done_, True))
    def own(self):
        import vs3dt_quality as wq
        f, _ = QFileDialog.getOpenFileName(self, "Water quality samples", "", "Tables (*.csv)")
        if not f: return
        try: n = len(wq.own(f))
        except (ValueError, OSError) as e: return self.note.setText(f"<b>{e}</b>")
        d = self.g.folder() / "data/quality"; d.mkdir(parents=True, exist_ok=True); to = d / "own_samples.csv"; Path(f).resolve() != to.resolve() and shutil.copyfile(f, to); self.file = str(to); (d / "samples.json").unlink(missing_ok=True); self.told(); self.note.setText(f"{n} results of these constituents.")
    def done_(self):
        import vs3dt_quality as wq
        if not self.on.isChecked(): self.s["quality"] = None; self.g.done("quality", "left out"); return self.g.next("quality")
        con = [k for k, w in self.con.items() if w.isChecked()]
        if not con: return self.note.setText("<b>Tick at least one constituent, or turn the water quality off.</b>")
        try: C, L, R = self.conc.values(), self.load.values(), self.rate.values()
        except ValueError as e: return self.note.setText(f"<b>{e}</b>")
        if any(x[c] < 0 for x in C for c in ("no3", "cl", "bod")) or any(x[c] < 0 for x in L for c in ("n_kg_ha_a", "cl_kg_ha_a", "bod_kg_ha_a")) or any(x["value"] < 0 for x in R) or C[1]["do"] < 0: return self.note.setText("<b>Only the oxygen of rain, irrigation and treatment plants may be below 0 (saturated).</b>")
        d = self.g.folder() / "data/quality"; d.mkdir(parents=True, exist_ok=True); vs.write_table(d / "land_loads.csv", L); self.s["quality"] = {**{k: x for k, x in (self.s.get("quality") or {}).items()}, "constituents": con, **{x["key"]: {c: float(x[c]) for c in wq.KEYS} for x in C}, "rates": {x["key"]: float(x["value"]) for x in R if abs(float(x["value"]) - wq.RATES[x["key"]]) > 1e-12}, "samples": "portal" if self.portal.isChecked() else None, "own_file": self.file}; self.g.done("quality", ", ".join(wq.NAMES[k].split(",")[0].lower() for k in con)); self.g.next("quality")

class Model(Window):
    title = "8. Model and run"; about = "The grid follows the land surface. Smaller cells take more time: start coarse, then refine."
    def build(self):
        s = self.s; f = QFormLayout(); self.box.addLayout(f); self.name = QLineEdit(self.g.suggest()); f.addRow("Name of the model", self.name); self.grid = QComboBox(); self.grid.addItem("Voronoi polygons, small along streams", "voronoi"); self.grid.addItem("Square cells", "rectangular"); self.grid.setCurrentIndex(s["grid"] == "rectangular"); f.addRow("Grid", self.grid)
        a = s["shed"]["area_km2"]; near = s["voronoi_m"][0] if s["voronoi_m"] else max(10., round(math.sqrt(a * 1e6 / 2500) / 2 / 5) * 5); far = s["voronoi_m"][1] if s["voronoi_m"] else near * 2.5; self.near, self.far, self.cell = spin(near, 1, 5000, 5, 0, "m"), spin(far, 1, 10000, 5, 0, "m"), spin(s["cell_m"] or far, 1, 10000, 5, 0, "m"); f.addRow("Voronoi cells along streams", self.near); f.addRow("Voronoi cells far from streams", self.far); f.addRow("Square cells", self.cell)
        high = s["shed"]["relief_m"] if "relief_m" in s["shed"] else float(np.ptp(np.percentile(s["shed"]["filled"][s["shed"]["mask"]], [2, 98])))
        if high > 100 and s["layers_m"] == [.1, .2, .3, .4, .5, 1., 1.5, 2., 4., 5.]: s["layers_m"] = s["layers_m"] + [10., 20.]; f.addRow("", label(f"The land rises {high:.0f} m, where the water table is often deep, so the layers go down to 45 m."))
        self.layers = QLineEdit(", ".join(f"{q:g}" for q in s["layers_m"])); f.addRow("Layer thicknesses from the top, m", self.layers); self.wt = spin(s["water_table_m"], 0, 200, .5, 2, "m"); f.addRow("Depth to water before the warm-up", self.wt); self.kz = spin(s["kz_ratio"], .001, 10, .1, 3); f.addRow("Kz/Kx of the soil", self.kz); self.np = spin(s["processes"], 1, 64, 1, 0); f.addRow("Processes", self.np); self.every = spin(s["output_days"] or max(1, vs.span(*s["dates"]).__len__() // 12), 1, 10000, 1, 0, "days"); f.addRow("Save the fields every", self.every); 
        self.over = QCheckBox("Water runs over the land and in streams"); self.over.setChecked(s["overland"]); f.addRow("Land surface", self.over); self.streams = spin(s["manning_stream"], .01, .3, .005, 3); f.addRow("Manning n of the streams", self.streams)
        c = s.get("channels") or dict(side=None, usgs=True, file=None); self.shape = QComboBox(); self.shape.addItem("Trapezoids", "trapezoid"); self.shape.addItem("Wide rectangles, as before version 1.6", "wide"); self.shape.setCurrentIndex(c["side"] is None); f.addRow("Shape of the streams", self.shape); self.side = spin(2. if c["side"] is None else c["side"], 0, 10, .25, 2); self.side.setToolTip("Metres across for each metre up the bank, where no measured or reported section is known"); f.addRow("Side slope where none is known", self.side)
        self.usgs = QCheckBox("Use channels measured at USGS stations in the watershed"); self.usgs.setChecked(bool(c.get("usgs"))); f.addRow("", self.usgs); self.cfile = c.get("file"); self.mine = label(""); self.addown, self.dropown = button("Add my own sections ...", self.own), button("Remove", lambda: self.put(None)); r = QHBoxLayout(); r.addWidget(self.addown); r.addWidget(self.dropown); r.addWidget(self.mine, 1); f.addRow("Surveyed or reported", r); self.put(self.cfile)
        self.fill = spin(s["fill_m"], 0, 20, .1, 2, "m"); f.addRow("Fill hollows up to this deep", self.fill); self.snow = QCheckBox("Snow, by the daily temperature"); self.snow.setChecked(s["snow"]); f.addRow("", self.snow)
        self.more = {}
        for k, t in (("culverts", "Culverts where roads cross streams"), ("water_use", "Irrigation, wastewater and discharges, from the state, the USGS and the EPA"), ("usgs_gauge", "Compare with the USGS stream gauges in the watershed")): self.more[k] = QCheckBox(t); self.more[k].setChecked(bool(s.get(k, "auto"))); f.addRow("", self.more[k])
        import vs3dt_hydro as hy
        self.points = hy.make_picker(self.g.iface, self.g.canvas, lambda: ([np.array(l.coords)[:, :2] for l in s["shed"]["streams"]], s["shed"]["crs"]), lambda x, y: hy.drained(s["shed"], x, y) if "drained_km2" in s["shed"] and "x" in s["shed"] else None); self.points.set(s.get("hydro_points")); f.addRow(label("Hydrographs at the outlet, and at these points"), self.points)
        self.over.toggled.connect(lambda on: [w.setEnabled(on) for w in (self.streams, self.shape, self.fill, self.snow, self.points, *self.more.values())] + [self.shaped()]); self.shape.currentIndexChanged.connect(lambda *_: self.shaped()); self.shaped()
        soil = any((self.g.folder() / "data").glob(f"{s['soils']}_*.npz")); self.size = label(""); self.box.addWidget(self.size); self.box.addWidget(label("<b>Loaded already, and not read again:</b> " + "; ".join(f"{n.lower()} ({self.g.finished[k]})" for k, n, _ in STEPS[1:7] if k in self.g.finished and (k != "soils" or soil)) + "." + ("" if soil else " The first run reads the soils and keeps them.")))
        for w in (self.near, self.far, self.cell, self.np): w.valueChanged.connect(lambda *_: self.guess())
        self.grid.currentIndexChanged.connect(lambda *_: self.guess()); self.layers.textChanged.connect(lambda *_: self.guess()); self.guess()
    def actions(self): self.foot.addWidget(button("Save", self.save)); self.foot.addWidget(button("Save and run", self.run_, True))
    def shaped(self): on = self.over.isChecked() and self.shape.currentData() == "trapezoid"; [w.setEnabled(on) for w in (self.side, self.usgs, self.addown, self.dropown)]
    def put(self, p): self.cfile = p; self.mine.setText(Path(p).name if p else "none"); self.dropown.setVisible(bool(p))
    def own(self, *_, path=None):
        """A table of surveyed or reported sections: read at once, so that mistakes show here."""
        import vs3dt_channels as vh
        p = path or QFileDialog.getOpenFileName(self, "Sections of the streams (CSV, metres): one row per section with x, y (or lon, lat), bottom_width_m or top_width_m, side_slope, depth_m; or one row per point with section, x, y, offset_m, elev_m", "", "Tables (*.csv)")[0]
        if not p: return
        said = []
        try: R = vh.own(p, self.s["shed"]["crs"], said.append)
        except (ValueError, KeyError, OSError) as e: self.note.setText(f"<b>This table can't be used.</b> {e}"); return
        from shapely.geometry import Point
        B = self.s["shed"]["boundary"].buffer(200); far = sum(not B.contains(Point(r["x"], r["y"])) for r in R); self.put(str(p)); self.note.setText(f"{len(R)} sections read" + (f"; <b>{far} of them lie outside the watershed</b>" if far else "") + "." + "".join("<br>" + q.strip() for q in said))
    def thick(self): q = [float(x) for x in self.layers.text().replace(";", ",").split(",") if x.strip()]; (min(q) > 0) or (_ for _ in ()).throw(ValueError); return q
    def guess(self):
        a = self.s["shed"]["area_km2"] * 1e6; vor = self.grid.currentData() == "voronoi"; [w.setEnabled(e) for w, e in ((self.near, vor), (self.far, vor), (self.cell, not vor))]
        try: nz = len(self.thick())
        except ValueError: return self.size.setText("<b>The layer thicknesses must be numbers above 0, with commas between them.</b>")
        L = sum(l.length for l in self.s["shed"]["streams"]); near, far = self.near.value(), max(self.near.value(), self.far.value()); band = min(a, L * 2 * near); n = band / near**2 + (a - band) / (.75 * far) ** 2 if vor else a / self.cell.value()**2; self.size.setText(f"About {n:,.0f} columns and {n * nz:,.0f} cells, down to {sum(self.thick()):g} m." + (" <b>That is a large model: expect hours for a year of days.</b>" if n * nz > 5e5 else ""))
    def save(self):
        s = self.s; name = "".join(c if c.isalnum() or c in "-_" else "_" for c in self.name.text().strip())
        if not name: self.note.setText("Give the model a name."); return False
        try: layers = self.thick()
        except ValueError: self.note.setText("The layer thicknesses must be numbers above 0."); return False
        if name != s["name"] and not self.g.rename(name): self.note.setText(f"<b>runs/{name} exists already. Choose another name.</b>"); return False
        c = dict(side=float(self.side.value()) if self.shape.currentData() == "trapezoid" else None, usgs=self.usgs.isChecked(), file=None)
        if self.cfile:                                             # a copy stays with the model
            d = self.g.folder() / "data/channels"; q = d / "own_sections.csv"; d.mkdir(parents=True, exist_ok=True)
            if Path(self.cfile).exists() and Path(self.cfile).resolve() != q.resolve(): shutil.copyfile(self.cfile, q)
            if not q.exists(): self.note.setText(f"<b>{self.cfile} is gone. Add your sections again, or remove them.</b>"); return False
            c["file"] = str(q); self.put(str(q))
        s.update(channels=c, hydro_points=self.points.values(), grid=self.grid.currentData(), voronoi_m=[float(self.near.value()), float(max(self.near.value(), self.far.value()))], cell_m=float(self.cell.value()), layers_m=layers, water_table_m=float(self.wt.value()), kz_ratio=float(self.kz.value()), processes=int(self.np.value()), output_days=int(self.every.value()), overland=self.over.isChecked(), manning_stream=float(self.streams.value()), fill_m=float(self.fill.value()), snow=self.snow.isChecked(), **{k: (s.get(k) or "auto") if w.isChecked() else None for k, w in self.more.items()}); f = self.g.save(); self.g.done("model", name); self.note.setText(f"Saved: {f}<br>In the notebook, set SETUP = \"{name}\" to build the same model again."); return True
    def run_(self):
        if self.save(): self.g.run()

class Calibrate(Window):
    title = "9. Calibration and uncertainty"; about = "Runs the finished model many times beside each other, with other factors, and keeps those that follow the measured streamflow, the water quality samples or both best. Fit the flow first, run the model again, and then fit the quality. Use a coarse grid: each round takes about as long as two runs of the model on one core. Stop ends it at once."
    def build(self):
        import datetime as dt
        a, b = (dt.date.fromisoformat(str(q)[:10]).year for q in ((self.s["climate"] or {}).get("start", "2020-01-01"), (self.s["climate"] or {}).get("end", "2020-12-31"))); cut = max(a, b - 1) if b > a else b; f = QFormLayout(); self.box.addLayout(f); y = lambda v: spin(v, 1980, 2100, 1, 0)
        d = self.g.folder(); flow = (d / "gauges.json").exists() and bool(json.loads((d / "gauges.json").read_text(encoding="utf-8")).get("gauges")); wet = (d / "wq_stations.json").exists(); self.what = QComboBox(); [self.what.addItem(t, k) for k, t, on in (("flow", "Streamflow of the USGS gauge", flow), ("quality", "Water quality samples", wet), ("both", "Streamflow and water quality, each for half", flow and wet)) if on]; f.addRow("Fit to", self.what); self.ways = flow, wet
        self.fit0, self.fit1, self.chk0, self.chk1 = y(min(a + 1, cut)), y(cut), y(b), y(b); f.addRow("Fit to the years from", self.fit0); f.addRow("to", self.fit1); f.addRow("Check on the years from", self.chk0); f.addRow("to", self.chk1); self.rounds = spin(3, 1, 6, 1, 0); f.addRow("Rounds of the search", self.rounds); self.n = spin(32, 8, 500, 8, 0); f.addRow("Draws for the uncertainty", self.n); self.par = spin(max(1, (os.cpu_count() or 2) - 2), 1, 64, 1, 0); f.addRow("Runs at the same time", self.par)
        self.box.addWidget(label("The factors found are saved in setup.json. Run the model again (step 8) to use them, on a finer grid if you like."))
    def actions(self): self.foot.addWidget(button("Uncertainty", lambda: self.go(True))); self.foot.addWidget(button("Calibrate", lambda: self.go(False), True))
    def go(self, band):
        d = self.g.folder()
        if not any(self.ways): return self.note.setText("<b>First run the model (step 8) with the USGS gauges ticked, or with water quality (step 7).</b> Without a gauge or samples in the watershed, the model can't be calibrated this way.")
        if band and not self.ways[0]: return self.note.setText("<b>The uncertainty needs a USGS gauge in the watershed,</b> because the draws are judged by measured streamflow.")
        import vs3dt_calibrate as vc; fit, chk = (int(self.fit0.value()), int(self.fit1.value())), (int(self.chk0.value()), int(self.chk1.value())); r = self.g.job("Uncertainty: many runs" if band else "Calibration: many runs", vc.session, d, fit, chk if chk[0] > fit[1] or chk[1] < fit[0] else None, int(self.rounds.value()), int(self.n.value()) if band else 0, int(self.par.value()), **({} if band else dict(what=self.what.currentData())))
        if r is None: return
        import matplotlib.pyplot as plt
        c, best, u = r; G = [("uncertainty", vc.plot_uncertainty(c, u, fit))] if band else [("calibration", vc.plot_fit(c, best, fit, chk if chk[0] > fit[1] or chk[1] < fit[0] else None) if c.sites else None), ("calibration_quality", vc.plot_quality(c, best))]; h = d / "plots"; h.mkdir(exist_ok=True); [(g.savefig(h / f"{n}.png", dpi=160), g.show()) for n, g in G if g is not None]
        if not band: self.s["calibration"] = {k: round(q, 4) for k, q in best["factors"].items() if abs(q - 1) > 1e-6}; q = best.get("quality", {}).get("fit") or {}; self.g.done("calibrate", ", ".join((["KGE " + format(best["fits"][c.sites[0]["site"]]["fit"]["kge"], ".2f")] if c.sites else []) + [f"{k.upper()} error {x['error']:.2g} mg/L" for k, x in q.items()]))
        self.note.setText(f"Done. The figures are in {h}, the tables in {d / 'calibration'}.")

class Advice(Window):
    title = "11. New data for the calibration"; about = "Says which new measurements would improve the calibration most: where, what to measure, and by which test. The model runs with each uncertain input a step up and a step down. From how much each place responds comes how much a measurement there would tell. Each line of the list adds to those above it. Calibrate as far as the present data allow first."
    def build(self):
        import vs3dt_advice as va
        self.va = va; d = self.g.folder(); f = QFormLayout(); self.box.addLayout(f); self.goal = QComboBox(); [self.goal.addItem(t, k) for k, t in va.GOALS.items()]; self.goal.setToolTip("What the new data should make more certain"); f.addRow("Make more certain", self.goal); self.kinds = {k: QCheckBox(f"{q[0]}: {q[1][0].lower() + q[1][1:]}") for k, q in va.KINDS.items()}; wet = (d / "model_quality.csv").exists()
        for k, w in self.kinds.items(): on = wet or not k.endswith("_sample"); w.setChecked(on); w.setEnabled(on); f.addRow("Possible measurements" if k == "well" else "", w)
        self.n = spin(10, 1, 50, 1, 0); f.addRow("Number of recommendations", self.n); self.zones = spin(3, 1, 8, 1, 0); self.zones.setToolTip("The conductivity of the soil can differ from the maps in each part by itself"); f.addRow("Parts of the watershed with their own soil error", self.zones); self.days = spin(730, 30, 20000, 30, 0); f.addRow("Days of the run to use, at most", self.days); self.both = QCheckBox("Two runs for each input, up and down (better, twice the time)"); self.both.setChecked(True); f.addRow("", self.both); self.par = spin(max(1, (os.cpu_count() or 2) - 2), 1, 64, 1, 0); f.addRow("Runs at the same time", self.par)
    def actions(self): self.foot.addWidget(button("Recommend new data", self.go, True))
    def go(self):
        k = [q for q, w in self.kinds.items() if w.isChecked()]
        if not k: return self.note.setText("<b>Choose at least one kind of measurement.</b>")
        r = self.g.job("New data: one or two runs for each uncertain input", self.va.recommend, self.g.folder(), int(self.n.value()), self.goal.currentData(), k, int(self.zones.value()), float(self.days.value()), int(self.par.value()), self.both.isChecked())
        if r is None: return
        self.va.add_qgis(r); q = r["rows"][0]; self.g.done("advice", f"{len(r['rows'])} places, first: {q['test'].lower()}"); os.path.exists(r["png"]) and __import__("qgis.PyQt.QtGui", fromlist=["x"]).QDesktopServices.openUrl(__import__("qgis.PyQt.QtCore", fromlist=["x"]).QUrl.fromLocalFile(r["png"]))
        self.note.setText("<br>".join(f"<b>{q['rank']}. {q['test']}</b> ({q['measure'][0].lower() + q['measure'][1:]}): lowers what is left by {q['gain']:.0f} %" for q in r["rows"]) + f"<br>The places are on the map. The list with depths, times and advice is in {r['folder']}.")

class Manage(Window):
    title = "10. Weather and land scenarios"; about = "For a model that is built and calibrated. Choose other weather, give areas a crop, irrigation, fertilizer and harvests, or both, and run them as a scenario beside the model, which itself stays as it is."
    FERT = [("date", "Date", "text"), ("n_kg_ha", "Nitrogen, kg/ha", True), ("cl_kg_ha", "Chloride, kg/ha", True), ("bod_kg_ha", "BOD, kg/ha", True), ("days", "Released over, days", True), ("depth_m", "Depth, m", True)]
    CUT = [("date", "Date", "text"), ("take", "Taken away, 0-1", True), ("residue", "Left as residue, 0-1", True), ("cover_after", "Plants left, 0-1", True), ("regrow_days", "Grown back in, days", True)]
    def build(self):
        import vs3dt_crops as vc, vs3dt_manage as vm, vs3dt_scenario as vx
        from qgis.PyQt.QtWidgets import QGroupBox, QListWidget, QListWidgetItem, QTabWidget
        self.vc, self.vx = vc, vx; self.vm = vm; self.setMinimumWidth(680); d = self.g.folder(); self.why = vm.ready(d); self.bands, self.pen, self.tool_ = [], None, None; self.now = -1; old = self.s.get("management") or {}
        if self.why: self.box.addWidget(label(f"<b>Not possible yet for {d.name}: {self.why}</b>")); return
        c = json.loads((d / "columns.json").read_text(encoding="utf-8")); z = np.load(d / "columns.npz"); w = z["area"] * z["inside"]; self.crs = c["crs"]; part = (z["part"] * w).sum(1) / w.sum(); self.classes = sorted(zip(map(int, z["codes"]), c["classes"], part), key=lambda q: -q[2]); [self.box.addWidget(label(t)) for t in vm.warnings(d)]; self.quality = vm.has_quality(d)
        self.areas = [{**vm.EMPTY, **a} for a in old.get("areas") or []] or [dict(vm.EMPTY, classes=[k for k, _, p in self.classes if k == 82 and p > 0])]
        r = QHBoxLayout(); r.addWidget(QLabel("Scenario")); self.name = QLineEdit(old.get("name") or "scenario_1"); r.addWidget(self.name, 1); self.box.addLayout(r); self.page = QTabWidget(); self.box.addWidget(self.page); self.page.addTab(self.sky(old.get("weather") or {}), "Weather"); land = QWidget(); page = QVBoxLayout(land); self.page.addTab(land, "Land"); r = QHBoxLayout(); r.addWidget(QLabel("Area")); self.pick = QComboBox(); self.pick.setEditable(True); self.pick.setInsertPolicy(QComboBox.InsertPolicy.NoInsert); self.pick.setMinimumContentsLength(16); r.addWidget(self.pick, 1); r.addWidget(button("Add", self.more)); r.addWidget(button("Remove", self.less)); page.addLayout(r)
        g = QGroupBox("Where"); r = QHBoxLayout(g); self.kind = QListWidget(); self.kind.setMaximumHeight(120); r.addWidget(self.kind, 1)
        for k, n, p in self.classes:
            i = QListWidgetItem(f"{n} ({100 * p:.1f} %)"); i.setFlags(i.flags() | Qt.ItemFlag.ItemIsUserCheckable); i.setData(Qt.ItemDataRole.UserRole, k); i.setCheckState(Qt.CheckState.Unchecked); self.kind.addItem(i)
        q = QVBoxLayout(); r.addLayout(q, 1); self.where = label(""); q.addWidget(self.where); u = QHBoxLayout(); q.addLayout(u); u.addWidget(button("Draw a field on the map", self.draw)); u.addWidget(button("Clear fields", self.wipe)); self.layer = QComboBox(); self.layer.setToolTip("A polygon layer of the project"); self.layer.addItem("No polygon layer", ""); q.addWidget(self.layer)
        for L in QgsProject.instance().mapLayers().values():
            if isinstance(L, QgsVectorLayer) and L.geometryType() in (2, getattr(getattr(Qgis, "GeometryType", None), "Polygon", 2)) and L.name() not in ("Watershed boundary", "Voronoi cells"): self.layer.addItem(L.name(), L.id())
        page.addWidget(g); self.what = QTabWidget(); page.addWidget(self.what); self.what.addTab(self.plants(), "Crop"); self.irr = QGroupBox("Irrigate this area"); self.irr.setCheckable(True); f = QGridLayout(self.irr); self.mode = QComboBox(); [self.mode.addItem(t, k) for k, t in (("demand", "Computed from crop demand, at most this each week"), ("daily", "My amount each day"), ("monthly", "My amount each month"), ("annual", "My amount each year"))]; self.unit = QComboBox(); [self.unit.addItem(t, t) for t in vm.UNITS]; self.mm = spin(0, 0, 100000, 1, 3); self.d0, self.d1 = QLineEdit(), QLineEdit(); self.day_file = None; self.day_text = label(""); self.day_row = QWidget(); u = QHBoxLayout(self.day_row); u.setContentsMargins(0, 0, 0, 0); u.addWidget(button("Read a daily table ...", self.daily)); u.addWidget(button("No table", lambda: self.daily(None))); u.addWidget(self.day_text, 1); self.month = [spin(0, 0, 10000, 1, 2) for _ in range(12)]; self.month_box = QWidget(); u = QGridLayout(self.month_box); u.setContentsMargins(0, 0, 0, 0); [(u.addWidget(QLabel(t), 2 * (i // 6), i % 6), u.addWidget(self.month[i], 2 * (i // 6) + 1, i % 6)) for i, t in enumerate(("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"))]; self.season = QWidget(); u = QHBoxLayout(self.season); u.setContentsMargins(0, 0, 0, 0); [u.addWidget(w) for w in (QLabel("From (month-day)"), self.d0, QLabel("to"), self.d1)]; self.src = QComboBox(); [self.src.addItem(t, k) for k, t in (("below", "Wells deeper than the model"), ("model", "The lowest layer of the model"), ("stream", "The larger streams"))]; self.cc = {k: spin(0, -1 if k == "do" else 0, 5000, 1, 2, "mg/L") for k in ("do", "no3", "cl", "bod")}; self.swap = QCheckBox("In place of the irrigation that the run has here")
        f.addWidget(self.mode, 0, 0, 1, 2); self.mode.setToolTip("The method of irrigation"); f.addWidget(self.mm, 0, 2); f.addWidget(self.unit, 0, 3); f.addWidget(self.season, 1, 0, 1, 4); f.addWidget(self.month_box, 2, 0, 1, 4); f.addWidget(self.day_row, 3, 0, 1, 4); f.addWidget(QLabel("Water from"), 4, 0); f.addWidget(self.src, 4, 1, 1, 3); self.mode.currentIndexChanged.connect(self.basis); [(f.addWidget(QLabel(t), 5, i), f.addWidget(self.cc[k], 6, i)) for i, (k, t) in enumerate((("do", "Oxygen (-1 = saturated)"), ("no3", "Nitrate-N"), ("cl", "Chloride"), ("bod", "BOD")))]; f.addWidget(self.swap, 7, 0, 1, 4); [w.setEnabled(self.quality) for w in self.cc.values()]; self.what.addTab(self.irr, "Irrigation")
        def table(tab, t, cols, one):
            g = QWidget(); b = QVBoxLayout(g); b.addWidget(label(t)); T = Table(cols); T.setMinimumHeight(110); b.addWidget(T); r = QHBoxLayout(); r.addStretch(1); r.addWidget(button("Add a line", lambda: self.line(T, one))); r.addWidget(button("Remove the line", lambda: self.line(T, None))); b.addLayout(r); self.what.addTab(g, tab); return g, T
        self.gf, self.fert = table("Fertilizer", "Give the part of the nitrogen that turns into nitrate. Dates: 04-20 is every year, 2025-04-20 only once.", self.FERT, vm.FERTILIZER); self.gf.setEnabled(self.quality); _, self.cut = table("Harvest", "The shares are of the nitrogen in the plants. Dates: 09-20 is every year, 2025-09-20 only once.", self.CUT, vm.HARVEST); self.fill()
        self.pick.activated.connect(lambda i: self.go_to(i)); self.show_(0)
    def actions(self):
        self.foot.addWidget(button("Compare the scenarios", self.compare)); self.runs = button("Run the scenario", self.run_, True); self.runs.setEnabled(not self.why); self.foot.addWidget(self.runs)
    # ---- weather
    WAYS = (("run", "As in the run"), ("change", "Changed rain, demand and temperature"), ("daily", "A wet year of the record, day by day"), ("monthly", "A wet year of the record, each month near steady state"))
    TOLD = dict(run="The scenario has the weather of the run, so that only the land differs.", change="The weather of the run, day by day, with these changes in it.",
                daily="The rain of at least the last 30 complete years is read from the rain source of the run. The model runs through the days of the driest year whose rain is at or above that of this share of the years: 80 % is number 24 of 30.",
                monthly="The driest year of at least the last 30 whose rain is at or above that of this share of the years. Each of its months is one long period with the mean rain and demand of that month, to show where the water table would settle if that weather lasted. Of the land, only crops can be used with it. If the table of results says that the water table still moves, give more days.")
    def sky(self, q):
        """The page of the weather."""
        w = QWidget(); b = QVBoxLayout(w); wet = q.get("wet_year") or {}; two = lambda x, one: [float(x)] * 12 if isinstance(x, (int, float)) else [float(y) for y in x or [one] * 12]; rain, warm = two(q.get("rain"), 1.), two(q.get("warmer_c"), 0.); et = q.get("et")
        self.way = QComboBox(); [self.way.addItem(t, k) for k, t in self.WAYS]; self.way.setCurrentIndex(self.way.findData(wet.get("data", "daily") if wet else "change" if q else "run")); b.addWidget(self.way); self.told = label(""); b.addWidget(self.told)
        self.wet_box = QWidget(); f = QFormLayout(self.wet_box); f.setContentsMargins(0, 0, 0, 0); self.share_ = spin(wet.get("percent", self.vx.WET_YEAR["percent"]), 1, 100, 5, 0, "% of the years"); f.addRow("At least as wet as", self.share_); self.years = spin(wet.get("years", self.vx.WET_YEAR["years"]), 30, 45, 1, 0, "years"); f.addRow("From the last", self.years); self.steady = spin(wet.get("steady_days", self.vx.WET_YEAR["steady_days"]), 30, 100000, 500, 0, "days"); f.addRow("Length of each month's period", self.steady); self.steady_text = f.labelForField(self.steady); b.addWidget(self.wet_box)
        self.change_box = QWidget(); f = QGridLayout(self.change_box); f.setContentsMargins(0, 0, 0, 0); self.each = QCheckBox("Give each month its own numbers"); self.each.setChecked(len(set(rain)) > 1 or len(set(warm)) > 1); f.addWidget(self.each, 0, 0, 1, 7)
        f.addWidget(QLabel("Rain, % of now"), 2, 0); f.addWidget(QLabel("Warmer by, °C"), 3, 0); self.rains, self.warms, self.heads = [], [], []
        for half in (0, 1):
            if half: f.addWidget(self.head_("Rain, % of now"), 5, 0); f.addWidget(self.head_("Warmer by, °C"), 6, 0)
            for i in range(6): m = 6 * half + i; h = self.head_(("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")[m]); a, c = spin(100 * rain[m], 0, 1000, 5, 1), spin(warm[m], -20, 20, .5, 2); f.addWidget(h, 1 + 3 * half, i + 1); f.addWidget(a, 2 + 3 * half, i + 1); f.addWidget(c, 3 + 3 * half, i + 1); self.rains.append(a); self.warms.append(c)
        self.own_et = QCheckBox("Own evaporative demand, % of now"); self.own_et.setToolTip("Without it, the demand follows the temperature, about 3 % for each °C"); self.own_et.setChecked(et is not None); self.et = spin(100 * float(np.mean(et)) if et is not None else 100., 1, 1000, 5, 1); f.addWidget(self.own_et, 7, 0, 1, 3); f.addWidget(self.et, 7, 3); self.lasting = QCheckBox("The warm-up gets the changes too, for a climate that has lasted"); self.lasting.setChecked(bool(q.get("warmup"))); f.addWidget(self.lasting, 8, 0, 1, 7); b.addWidget(self.change_box)
        r = QHBoxLayout(); r.addStretch(1); self.look = button("Show this weather", self.show_sky); r.addWidget(self.look); b.addLayout(r); b.addStretch(1); self.way.currentIndexChanged.connect(self.turned); self.each.toggled.connect(self.turned); self.own_et.toggled.connect(self.turned); self.turned(); return w
    def head_(self, t): w = QLabel(t); self.heads.append(w); return w
    def turned(self, *_):
        """Show what the chosen weather needs."""
        k = self.way.currentData(); on = self.each.isChecked(); self.told.setText(self.TOLD[k]); self.wet_box.setVisible(k in ("daily", "monthly")); self.steady.setVisible(k == "monthly"); self.steady_text.setVisible(k == "monthly"); self.change_box.setVisible(k == "change"); [w.setVisible(on) for w in (*self.heads, *self.rains[1:], *self.warms[1:])]; self.et.setEnabled(self.own_et.isChecked()); self.look.setEnabled(k != "run")
    def weather(self):
        """What the page of the weather says, as vs3dt_scenario wants it; None = that of the run."""
        k = self.way.currentData()
        if k == "run": return None
        if k != "change": return dict(wet_year=dict(percent=float(self.share_.value()), years=int(self.years.value()), data=k, steady_days=float(self.steady.value())))
        one = lambda W, by: [round(w.value() * by, 6) for w in W] if self.each.isChecked() else round(W[0].value() * by, 6)
        return dict(rain=one(self.rains, .01), warmer_c=one(self.warms, 1.), et=round(self.et.value() * .01, 6) if self.own_et.isChecked() else None, warmup=self.lasting.isChecked())
    def show_sky(self):
        """Table and figure of this weather beside that of the run, or of the wet year beside the others."""
        if not self.keep(): return
        q = self.weather(); d = self.g.folder(); c = self.s.get("climate") or {}
        try:
            if q.get("wet_year"):
                W = self.g.job("Looking for the wet year", self.vx.find_wet, d, q)
                if W is None: return
                _, f = self.vx.preview_wet(None, None, None, None, q, self.g.say, W); t = f"The {q['wet_year']['percent']:g} % wet year is {W['year']}, number {W['number']} of {len(W['rows'])} from the driest. The setup window has its months."
            else: _, f = self.vx.preview(vs.read_climate(d / c["file"]), q, d / "data/climate/weather_scenario.csv", self.g.say); t = f"The months are in the setup window and in {d / 'data/climate/weather_scenario.csv'}."
        except (ValueError, OSError, KeyError) as e: return self.note.setText(f"<b>{e}</b>")
        f.show(); self.note.setText(t)
    # ---- crops
    def plants(self):
        """The page of the crop of an area."""
        w = QWidget(); b = QVBoxLayout(w); b.addWidget(label("What is planted on this area, from the plant database of SWAT+. The numbers are general ones: put in your own dates and values.")); f = QGridLayout(); b.addLayout(f); self.crops = {r["name"]: r for r in self.vc.table()}; self.crop = QComboBox(); self.crop.setMaxVisibleItems(25); self.crop.addItem("As the land is now", ""); [self.crop.addItem(f"{r['description']} ({k})", k) for k, r in self.crops.items()]; f.addWidget(QLabel("Crop"), 0, 0); f.addWidget(self.crop, 0, 1, 1, 3); self.sow, self.reap = QLineEdit(), QLineEdit(); self.root, self.lai, self.kcb = spin(1, .05, 59, .1, 2, "m"), spin(1, .1, 12, .5, 2), spin(1, .05, 1.99, .05, 3)
        for i, (t, x) in enumerate((("Planted (month-day)", self.sow), ("Harvested (month-day)", self.reap), ("Depth of the roots", self.root), ("Leaf area index, full growth", self.lai), ("Demand at full growth / reference", self.kcb))): f.addWidget(QLabel(t), 1 + i // 2, 2 * (i % 2)); f.addWidget(x, 1 + i // 2, 2 * (i % 2) + 1)
        self.crop_text = label(""); b.addWidget(self.crop_text); b.addStretch(1); self.crop.currentIndexChanged.connect(lambda *_: self.planted()); return w
    def planted(self, own=None):
        """Put the numbers of the chosen crop in the window, with your own values in them."""
        r = self.crops.get(self.crop.currentData()); [x.setEnabled(r is not None) for x in (self.sow, self.reap, self.root, self.lai, self.kcb)]
        if r is None: self.sow.clear(); self.reap.clear(); self.crop_text.setText(""); return
        q = {**r, "kcb": self.vc.peak(r), **{k: x for k, x in (own or {}).items() if x is not None}}; year = r["type"] != "perennial"; self.sow.setText(q["plant"] or ""); self.reap.setText(q["harvest"] or ""); self.sow.setEnabled(year); self.reap.setEnabled(year); self.root.setValue(q["root_depth_m"]); self.lai.setValue(q["lai"]); self.kcb.setValue(q["kcb"])
        self.crop_text.setText(("" if year else "A lasting crop: it has no planting date, and cuts of hay are not in its growth. ") + f"Roots and leaves are from SWAT+, the demand at full growth from {'FAO-56' if r['kcb'] else 'the rule of SWAT, since FAO-56 does not have this crop'}" + (". The dates are assumptions." if year else "."))
    def grown(self):
        """The crop of the window: its name, and only those values that differ from the list."""
        r = self.crops.get(self.crop.currentData())
        if r is None: return None
        q = dict(name=r["name"]); [q.update({k: round(w.value(), 4)}) for k, w, x in (("root_depth_m", self.root, r["root_depth_m"]), ("lai", self.lai, r["lai"]), ("kcb", self.kcb, self.vc.peak(r))) if abs(w.value() - x) > 6e-3]
        if r["type"] != "perennial": [q.update({k: w.text().strip()}) for k, w in (("plant", self.sow), ("harvest", self.reap)) if w.text().strip() != r[k]]
        self.vc.find(q); return q
    def fill(self): self.pick.blockSignals(True); self.pick.clear(); [self.pick.addItem(a["name"]) for a in self.areas]; self.pick.blockSignals(False)
    def line(self, T, one):
        try: R = T.values()
        except ValueError as e: return self.note.setText(f"<b>{e}</b>")
        if one: R.append(dict(one))
        elif R: R.pop(T.currentRow() if T.currentRow() >= 0 else -1)
        T.fill(R); T.setMinimumHeight(110)
    def show_(self, i):
        """Put area i in the window."""
        self.now = i; a = self.areas[i]; q = {**self.vm.IRRIGATION, **(a["irrigation"] or {})}; self.pick.setCurrentIndex(i); self.pick.setEditText(a["name"]); p = a.get("crop"); p = dict(name=p) if isinstance(p, str) else p or {}; self.crop.blockSignals(True); self.crop.setCurrentIndex(max(0, self.crop.findData(p.get("name") or ""))); self.crop.blockSignals(False); self.planted(p)
        for n in range(self.kind.count()): w = self.kind.item(n); w.setCheckState(Qt.CheckState.Checked if w.data(Qt.ItemDataRole.UserRole) in a["classes"] else Qt.CheckState.Unchecked)
        self.irr.setChecked(bool(a["irrigation"])); self.mode.setCurrentIndex(self.mode.findData(q["basis"])); self.unit.setCurrentIndex(self.unit.findData(q["unit"])); self.mm.setValue(float(q["amount"])); [w.setValue(float(x)) for w, x in zip(self.month, q["months"])]; self.day_file = q["file"]; self.basis(); self.d0.setText(q["first"]); self.d1.setText(q["last"]); self.src.setCurrentIndex(self.src.findData(q["source"])); self.swap.setChecked(bool(q["replace"])); [w.setValue(float({**self.vm.IRRIGATION["water"], **q["water"]}[k])) for k, w in self.cc.items()]; self.fert.fill([{**self.vm.FERTILIZER, **f} for f in a["fertilizer"]]); self.cut.fill([{**self.vm.HARVEST, **f} for f in a["harvest"]]); [T.setMinimumHeight(110) for T in (self.fert, self.cut)]; j = self.layer.findData(a.get("layer_id") or ""); self.layer.setCurrentIndex(max(0, j)); self.fields()
    def keep(self):
        """Take what is in the window into the area it belongs to. False if a number is wrong."""
        a = self.areas[self.now]
        try: a["fertilizer"], a["harvest"], a["crop"] = self.fert.values(), self.cut.values(), self.grown()
        except ValueError as e: self.note.setText(f"<b>{e}</b>"); return False
        a["name"] = self.pick.currentText().strip() or f"Area {self.now + 1}"; a["classes"] = [w.data(Qt.ItemDataRole.UserRole) for n in range(self.kind.count()) for w in [self.kind.item(n)] if w.checkState() == Qt.CheckState.Checked]; a["irrigation"] = dict(basis=self.mode.currentData(), unit=self.unit.currentData(), amount=float(self.mm.value()), months=[float(w.value()) for w in self.month], file=self.day_file, first=self.d0.text().strip(), last=self.d1.text().strip(), source=self.src.currentData(), replace=self.swap.isChecked(), water={k: float(w.value()) for k, w in self.cc.items()}) if self.irr.isChecked() else None; k = self.layer.currentData(); a["layer_id"] = k or None
        if not k: a["layer"] = None
        else:
            try: a["layer"] = self.saved(QgsProject.instance().mapLayer(k), self.now)
            except (RuntimeError, AttributeError) as e: self.note.setText(f"<b>The layer cannot be read: {e}</b>"); return False
        self.pick.setItemText(self.now, a["name"]); self.s["management"] = dict(name=self.name.text().strip(), areas=self.areas, weather=self.weather())
        try: self.g.save()
        except OSError as e: self.g.say(f"The setup could not be saved: {e}")
        return True
    def saved(self, L, n):
        """The file of a layer; a scratch layer is saved with the run first."""
        if L.providerType() == "ogr" and not L.subsetString(): return L.source()
        from qgis.core import QgsVectorFileWriter
        o = QgsVectorFileWriter.SaveVectorOptions(); o.driverName = "GPKG"; f = self.g.folder() / f"data/management_{n + 1}.gpkg"; f.unlink(missing_ok=True); e = QgsVectorFileWriter.writeAsVectorFormatV3(L, str(f), QgsProject.instance().transformContext(), o)
        if e[0] != QgsVectorFileWriter.WriterError.NoError: raise RuntimeError(e[1])
        return str(f)
    def basis(self, *_):
        """Show what the chosen way of giving irrigation needs."""
        k = self.mode.currentData(); table = k == "daily" and bool(self.day_file); self.mm.setVisible(k != "monthly" and not table); self.season.setVisible(k != "monthly" and not table); self.month_box.setVisible(k == "monthly"); self.day_row.setVisible(k == "daily"); self.day_text.setText(f"With {Path(self.day_file).name}" if self.day_file else "Or a CSV with date and amount, day by day")
    def daily(self, f=""):
        """A table with the irrigation of each day; it is kept with the run."""
        if f is None: self.day_file = None; return self.basis()
        f, _ = QFileDialog.getOpenFileName(self, "Irrigation of each day", "", "Tables (*.csv)")
        if f: self.take(f)
    def take(self, f):
        b = self.vm.Base(self.g.folder())
        try: x = self.vm.given(dict(basis="daily", unit=self.unit.currentData(), file=f), b.start, b.days, self.pick.currentText())
        except ValueError as e: return self.note.setText(f"<b>{e}</b>")
        d = self.g.folder() / "data"; to = d / f"irrigation_{Path(f).name}"; Path(f).resolve() != to.resolve() and Path(f).parent.resolve() != d.resolve() and shutil.copyfile(f, to); self.day_file = str(to if to.exists() else f); self.basis(); self.note.setText(f"Irrigation on {int((x > 0).sum())} days of the run, {x.sum() / self.vm.UNITS[self.unit.currentData()]:,.1f} {self.unit.currentData()} in all.")
    def go_to(self, i):
        if i == self.now or i < 0: return
        t = self.pick.itemText(i); self.pick.setEditText(self.areas[self.now]["name"])
        if self.keep(): self.show_(i)
        else: self.pick.setCurrentIndex(self.now)
    def more(self):
        if self.keep(): self.areas.append(dict(json.loads(json.dumps(self.vm.EMPTY)), name=f"Area {len(self.areas) + 1}")); self.fill(); self.show_(len(self.areas) - 1)
    def less(self):
        if len(self.areas) < 2: return self.note.setText("A scenario needs one area.")
        self.areas.pop(self.now); self.fill(); self.show_(max(0, self.now - 1))
    # ---- fields drawn on the map
    def draw(self):
        from qgis.gui import QgsRubberBand
        c = self.g.canvas; self.stop_drawing(); self.pen = []; self.tool_ = QgsMapToolEmitPoint(c); self.tool_.canvasClicked.connect(self.corner); c.setMapTool(self.tool_); self.note.setText("Click the corners of the field on the map. Click with the right button to close it.")
    def corner(self, p, b):
        if self.pen is None: return
        if b == Qt.MouseButton.RightButton:
            if len(self.pen) > 2: t = self.g.to_map(self.crs); R = Qgis.TransformDirection.Reverse if hasattr(Qgis, "TransformDirection") else QgsCoordinateTransform.ReverseTransform; self.areas[self.now]["polygons"].append([[round(q.x(), 1), round(q.y(), 1)] for q in (t.transform(x, R) for x in self.pen)]); self.note.setText("")
            else: self.note.setText("A field needs at least three corners.")
            self.stop_drawing(); self.fields(); return
        self.pen.append(QgsPointXY(p)); self.fields()
    def stop_drawing(self):
        self.pen = None
        if self.tool_ is not None: self.g.canvas.unsetMapTool(self.tool_); self.tool_ = None
    def wipe(self): self.stop_drawing(); self.areas[self.now]["polygons"] = []; self.fields()
    def fields(self):
        """The fields of this area on the map."""
        from qgis.gui import QgsRubberBand
        self.clean(); t = self.g.to_map(self.crs); kind = getattr(getattr(Qgis, "GeometryType", None), "Polygon", 2); P = self.areas[self.now]["polygons"]
        for q in [[t.transform(QgsPointXY(*x)) for x in p] for p in P] + ([self.pen] if self.pen else []): b = QgsRubberBand(self.g.canvas, kind); b.setColor(QColor(46, 139, 87, 90)); b.setStrokeColor(QColor(20, 90, 50)); b.setWidth(2); [b.addPoint(x) for x in q]; self.bands.append(b)
        self.where.setText(f"{len(P)} drawn fields." if P else "Tick kinds of land cover, or draw fields, or choose a layer. With both, only the ticked kinds inside the fields count.")
    def clean(self): [self.g.canvas.scene().removeItem(b) for b in self.bands]; self.bands = []
    def hideEvent(self, e):
        if not self.why: self.stop_drawing(); self.clean()
        super().hideEvent(e)
    def showEvent(self, e):
        super().showEvent(e)
        if not self.why: self.fields()
    # ---- run and compare
    def run_(self):
        if not self.keep(): return
        d = self.g.folder(); n = self.name.text().strip(); q = self.weather(); A = [a for a in json.loads(json.dumps(self.areas)) if any(a.get(k) for k in ("crop", "irrigation", "fertilizer", "harvest"))]; none = [a["name"] for a in A if not (a["classes"] or a["polygons"] or a["layer"])]
        if not A and not q: return self.note.setText("<b>Nothing is changed yet.</b> Choose other weather, or give an area a crop, irrigation, fertilizer or a harvest.")
        if none: return self.note.setText(f"<b>{none[0]} has no place yet.</b> Tick kinds of land cover, draw a field or choose a layer.")
        r = self.g.job(f"Scenario {n}", self.work_, d, n, A, q)
        if r is None: return
        self.g.done("manage", ", ".join(self.vm.scenarios(d)))
        if not (q or {}).get("wet_year"): return self.compare()
        try: _, f = self.vx.months(d, r.name, log=self.g.say)
        except (ValueError, OSError) as e: return self.note.setText(f"<b>{e}</b>")
        f.show()
        if q["wet_year"]["data"] == "daily": self.compare()
        self.note.setText(f"The depth and the elevation of the water table for each month are in {r}: water_table_months.csv, water_table_columns.csv, and as maps in the folder maps.")
    def work_(self, d, name, areas, weather, log=print):
        """Build and run, outside the main thread, with the parallel version of VS3DT where this computer has one."""
        import vs3dt_laptop as vp, vs3dt_tools as v
        return self.vx.run(d, name, areas, weather, vp.fast(v, log=log), log)
    def compare(self):
        d = self.g.folder()
        try: rows, f = self.vx.compare(d, log=self.g.say)
        except (ValueError, OSError) as e: return self.note.setText(f"<b>{e}</b>")
        f.show(); self.note.setText(f"The table is in {d / 'scenarios/comparison.csv'}, and in the setup window; the figure is comparison.png beside it.")

STEPS = [("outlet", "Outlet", Outlet), ("elevation", "Elevation and watershed", Elevation), ("soils", "Soils", Soils), ("geology", "Geologic units", Geology), ("weather", "Dates and weather", Weather), ("vegetation", "Vegetation and roots", Vegetation), ("quality", "Water quality (optional)", Quality), ("model", "Model and run", Model), ("calibrate", "Calibration and uncertainty", Calibrate), ("manage", "Weather and land scenarios", Manage), ("advice", "New data for the calibration", Advice)]

class Hub(QDialog):
    """The list of steps, with what was chosen, and the log."""
    def __init__(self, g):
        super().__init__(g.iface.mainWindow(), Qt.WindowType.Tool); self.setWindowTitle("VS3DT guided setup"); self.setMinimumWidth(400); b = QVBoxLayout(self); b.addWidget(label("Build a model of a watershed from public data. Follow the steps, or go back to any of them.")); q = QGridLayout(); b.addLayout(q); self.step, self.info = {}, {}
        for i, (k, name, _) in enumerate(STEPS): self.step[k] = button(f"{i + 1}. {name}", lambda k=k: g.open(k)); self.info[k] = label(""); q.addWidget(self.step[k], i, 0); q.addWidget(self.info[k], i, 1)
        self.old = button("Open a finished run ...", lambda: __import__("vs3dt_show").window(g.iface, ROOT / "runs")); q.addWidget(self.old, len(STEPS), 0); q.addWidget(label("Its maps, hydrographs and uncertainty, without the steps."), len(STEPS), 1)
        q.setColumnStretch(1, 1); self.what = label("", True); self.bar = QProgressBar(); self.bar.setRange(0, 0); self.bar.hide(); self.log = QPlainTextEdit(); self.log.setReadOnly(True); self.log.setMinimumHeight(130); self.log.setMaximumBlockCount(4000); self.halt = button("Stop", g.stop); self.halt.setEnabled(False); r = QHBoxLayout(); r.addWidget(self.bar, 1); r.addStretch(0); r.addWidget(self.halt); b.addWidget(self.what); b.addLayout(r); b.addWidget(self.log)

class Writer:
    """Takes the place of the screen, also for other threads: text is shown by the timer of the main thread."""
    def __init__(self, q): self.q = q
    def write(self, t): self.q.append(t); return len(t)
    def flush(self): pass

class Guide(QObject):
    def __init__(self, iface):
        super().__init__(iface.mainWindow()); self.iface = iface; self.windows = {}; self.text = collections.deque(); self.working = False; self.marker = None; self.tool = None; self.canvas = iface.mapCanvas(); self.error = None; self.token = Token(); self.doing = ""
        self.state = self.fresh()
        self.finished = {}; self.hub = Hub(self); self.timer = QTimer(self); self.timer.timeout.connect(self.flush); self.timer.start(150); self.update()
    @staticmethod
    def fresh(): return dict(name="", lonlat=None, adjacent=[], stream_name=None, snap_m=100., stream_km2=.1, shed=None, dem=None, dem_source="", soils="polaris", geology=None, soil_depth_m=2., dates=None, climate=None, spinup_days=1000, vegetation=None, roots_to_water=False, grid="voronoi", voronoi_m=None, cell_m=None, layers_m=[.1, .2, .3, .4, .5, 1., 1.5, 2., 4., 5.], water_table_m=1.5, kz_ratio=.5, processes=4, output_days=None, model="3D", quality=None, management=None, overland=True, manning_stream=.045, fill_m=.5, snow=True, channels=dict(side=2., usgs=True, file=None))
    # ---- map
    def basemap(self, new):
        p = QgsProject.instance(); L = next((l for l in p.mapLayers().values() if l.name() == "USGS Topo"), None)
        if L is None:
            L = QgsRasterLayer(TOPO, "USGS Topo", "wms")
            if not L.isValid(): self.say("The USGS Topo map does not load. Check the internet connection."); return
            p.addMapLayer(L, False); p.layerTreeRoot().addLayer(L)
        if new: p.setCrs(QgsCoordinateReferenceSystem("EPSG:3857")); self.canvas.setDestinationCrs(p.crs()); QTimer.singleShot(300, lambda: self.zoom(QgsRectangle(*US)))
    def zoom(self, r): self.canvas.setExtent(r); self.canvas.refresh()
    def to_map(self, crs=4326): return QgsCoordinateTransform(QgsCoordinateReferenceSystem("EPSG:4326") if crs == 4326 else QgsCoordinateReferenceSystem.fromWkt(crs), self.canvas.mapSettings().destinationCrs(), QgsProject.instance())
    def pick(self):
        if self.tool is None: self.tool = QgsMapToolEmitPoint(self.canvas); self.tool.canvasClicked.connect(self.clicked)
        self.canvas.setMapTool(self.tool)
    catch = None                                                  # what gets the next click in place of the outlet
    def unpick(self):
        if self.tool is not None: self.canvas.unsetMapTool(self.tool)
    def clicked(self, p, *_): q = self.to_map().transform(QgsPointXY(p), Qgis.TransformDirection.Reverse if hasattr(Qgis, "TransformDirection") else QgsCoordinateTransform.ReverseTransform); (self.catch or self.set_outlet)(q.x(), q.y())
    def set_outlet(self, lon, lat, zoom=False):
        self.mark(lon, lat)
        if "outlet" in self.windows: self.windows["outlet"].put(lon, lat); self.windows["outlet"].note.setText("Press Next, or click again to move the point.")
        if zoom: p = self.to_map().transform(QgsPointXY(lon, lat)); k = 4000 if self.canvas.mapUnits() == Qgis.DistanceUnit.Meters else .04; self.zoom(QgsRectangle(p.x() - k, p.y() - k, p.x() + k, p.y() + k))
    def mark(self, lon, lat):
        if self.marker is None: self.marker = QgsVertexMarker(self.canvas); self.marker.setColor(QColor("#d1002c")); self.marker.setIconSize(16); self.marker.setPenWidth(3)
        self.marker.setCenter(self.to_map().transform(QgsPointXY(lon, lat)))
    def layers(self, new):
        """Put layers in the group of the setup; one with the same name is replaced."""
        p = QgsProject.instance(); r = p.layerTreeRoot(); g = r.findGroup("VS3DT setup") or r.insertGroup(0, "VS3DT setup")
        for L in reversed(new):
            if not L.isValid(): self.say(f"The layer '{L.name()}' could not be shown"); continue
            p.removeMapLayers([q.layerId() for q in g.findLayers() if q.name() == L.name()]); p.addMapLayer(L, False); g.insertLayer(0 if L.name() in ("Outlet", "Streams", "Watershed boundary") else len(g.children()), L)
    def drop(self, *names):
        """Take layers of the setup out of the project, before their file is written again."""
        p = QgsProject.instance(); g = p.layerTreeRoot().findGroup("VS3DT setup"); g is None or p.removeMapLayers([q.layerId() for q in g.findLayers() if q.name() in names])
    def suggest(self):
        """The name of the model: that of its stream, unless you gave it one."""
        old = self.state["name"]; t = vn.folder_name((self.state["shed"] or {}).get("stream"))
        if not t or not (old.startswith("watershed_") and old[10:].isdigit()): return old
        n, k = t, 2
        while (ROOT / "runs" / n).exists(): n = f"{t}_{k}"; k += 1
        return n
    def show_watershed(self, w, zoom=True):
        f = Path(w["dem"]).with_name("watershed.gpkg"); out = []
        for n, t, s in (("outlet", "Outlet", QgsMarkerSymbol.createSimple({"name": "star", "color": "255,0,0", "size": "4"})), ("streams", "Streams", QgsLineSymbol.createSimple({"color": "31,111,214", "width": "0.6"})), ("boundary", "Watershed boundary", QgsFillSymbol.createSimple({"style": "no", "outline_color": "200,0,40", "outline_width": "0.8"}))):
            L = QgsVectorLayer(f"{f}|layername={n}", t, "ogr"); out.append(L)
            if L.isValid(): L.renderer().setSymbol(s); n == "streams" and vl.write_names(L)
        self.layers(out); b = w["boundary"].bounds
        if zoom: r = self.to_map(w["crs"]).transformBoundingBox(QgsRectangle(*b)); r.scale(1.15); self.zoom(r)
    def show_geology(self, g):
        if not str(g["map"]).endswith(".gpkg"): return
        L = QgsVectorLayer(f"{g['map']}|layername=units", "Geologic units", "ogr"); L.setRenderer(QgsCategorizedSymbolRenderer("unit", [QgsRendererCategory(r["unit"], QgsFillSymbol.createSimple({"color": COLORS[i % len(COLORS)], "outline_color": "90,90,90", "outline_width": "0.2"}), r["name"]) for i, r in enumerate(g["rows"])])); L.setOpacity(.55); self.layers([L])
    def show_raster(self, f, name): L = QgsRasterLayer(str(f), name, "gdal"); L.setOpacity(.6); self.layers([L]); n = QgsProject.instance().layerTreeRoot().findLayer(L.id()); n and n.setItemVisibilityChecked(False)
    # ---- steps
    NEED = dict(elevation="lonlat", soils="shed", geology="shed", weather="shed", vegetation="climate", quality="vegetation", model="vegetation", calibrate="vegetation", manage="vegetation", advice="vegetation")
    def open(self, k):
        if self.working: return
        for w in self.windows.values(): w.close(); w.deleteLater()
        self.windows = {}; w = self.windows[k] = dict((s[0], s[2]) for s in STEPS)[k](self); h = self.hub.geometry(); m = self.iface.mainWindow().geometry()
        if not self.hub.isVisible(): self.hub.show()
        if not getattr(self, "placed", False): self.hub.move(m.right() - 430, m.top() + 90); self.placed = True; h = self.hub.geometry()
        w.move(m.left() + 60, m.bottom() - w.sizeHint().height() - 90 if k == "outlet" else m.top() + 110); w.show(); w.raise_(); self.current = k
        if k == "outlet": self.pick()
        self.update()
    def update(self):
        for k, _, _ in STEPS: self.hub.step[k].setEnabled(not self.working and (k not in self.NEED or bool(self.state[self.NEED[k]]))); self.hub.info[k].setText(self.finished.get(k, ""))
    def done(self, k, text):
        self.finished[k] = text; self.update()
        if self.state["shed"]:                                   # kept after every step, so that the setup can be continued after a restart
            try: self.save()
            except OSError as e: self.say(f"The setup could not be saved: {e}")
    def next(self, k):
        """Open the first step after k that is not done yet."""
        n = [s[0] for s in STEPS]; self.open(next((q for q in n[n.index(k) + 1:-3] if q not in self.finished and not (q == "quality" and "model" in self.finished)), "model"))
    def resume(self, name):
        """Take up a saved model where it was left."""
        if not name: return
        r = self.job("Reading the saved setup", vs.resume_setup, ROOT / "runs" / name)
        if r is None: return
        s, steps = r; self.state = {**self.fresh(), **{k: v for k, v in s.items() if v is not None or k in ("geology",)}}; self.finished = steps; self.mark(*self.state["lonlat"]); self.show_watershed(self.state["shed"])
        if self.state["geology"]: self.show_geology(self.state["geology"])
        if self.state["vegetation"]: self.show_raster(self.state["vegetation"]["map"], "Land cover")
        if "names" not in self.state["shed"]:                    # a setup of an older version
            w = self.state["shed"]; d = ROOT / "runs" / name / "data"
            if self.job("Looking up the names of the streams", vn.name, w, w["crs"], d / "stream_names.json", self.state["stream_name"]) is not None and not w.get("no_answer"): self.drop("Outlet", "Streams", "Watershed boundary"); ww.save_layers(d / "watershed.gpkg", w, w["crs"]); self.show_watershed(w)
        self.say(f"Continuing {name}. Loaded already: " + ", ".join(n.lower() for k, n, _ in STEPS if k in steps)); self.update(); self.next("outlet")
    def forget(self):
        """A new watershed: what was read for the old one no longer fits."""
        self.state.pop("snap_run", None); self.state.pop("hydro_points", None); self.state.update(channels=dict(self.state["channels"], file=None), management=None, quality=self.state.get("quality") and dict(self.state["quality"], own_file=None), shed=None, dem=None, geology=None, climate=None, vegetation=None, voronoi_m=None, cell_m=None, output_days=None); self.finished = {}; lon, lat = self.state["lonlat"] or (None, None)
        if lon is not None: self.finished["outlet"] = f"{lat:.5f}, {lon:.5f}"
        self.update()
    def folder(self):
        if not self.state["name"]:
            n = 1
            while (ROOT / "runs" / f"watershed_{n}").exists(): n += 1
            self.state["name"] = f"watershed_{n}"
        f = ROOT / "runs" / self.state["name"]; (f / "data").mkdir(parents=True, exist_ok=True); return f
    def rename(self, name):
        old, new = self.folder(), ROOT / "runs" / name
        if new.exists(): return False
        p = QgsProject.instance(); g = p.layerTreeRoot().findGroup("VS3DT setup"); had = [] if g is None else [q.name() for q in g.findLayers()]
        if g is not None: p.removeMapLayers([q.layerId() for q in g.findLayers()])
        old.rename(new); fix = lambda v: {k: fix(q) for k, q in v.items()} if isinstance(v, dict) and "mask" not in v else [fix(q) for q in v] if isinstance(v, list) else str(new) + v[len(str(old)):] if isinstance(v, str) and v.startswith(str(old) + "/") else v
        for k in ("dem", "geology", "climate", "vegetation", "quality", "management"): self.state[k] = fix(self.state[k])
        self.state["shed"]["dem"] = self.state["dem"]; self.state["name"] = name
        if "Streams" in had: self.show_watershed(self.state["shed"])
        if "Geologic units" in had: self.show_geology(self.state["geology"])
        if "Land cover" in had: self.show_raster(self.state["vegetation"]["map"], "Land cover")
        return True
    def save(self):
        s = dict(self.state); w = s.pop("shed"); s["outlet"] = [float(q) for q in vs.transform([s["lonlat"]], 4326, w["crs"])[0]]; s["more_outlets"] = [[float(v) for v in q] for q in vs.transform(s["adjacent"], 4326, w["crs"])] if s["adjacent"] else []; s["stream"] = w.get("stream") or ""; s["stream_official"] = w.get("official") or ""; s["area_km2"] = w["area_km2"]; s["crs"] = w["crs"]; s["made"] = time.strftime("%Y-%m-%d"); s.pop("dates"); s["steps"] = self.finished; s["unfinished"] = [n for k, n in (("climate", "weather"), ("vegetation", "vegetation"), ("voronoi_m", "model")) if not s[k]]; return vs.save_setup(self.folder(), s)
    # ---- work outside the main thread, so that the map and the windows stay alive
    def say(self, t):
        q = mine()
        if q is None or not q.stopped: self.text.append(str(t).rstrip() + "\n")
    def stop(self):
        """Give up the job of the moment. The windows are free at once; a request that is still open ends by itself, and its answer is not used."""
        if self.working and not self.token.stopped: self.token.stop(); self.say("Stop")
    def begin(self, text): self.working = True; self.token = Token(); self.doing = text; self.hub.halt.setEnabled(True); self.hub.bar.show(); self.update(); self.tell()
    def end(self): self.working = False; self.doing = ""; self.hub.what.setText(""); self.hub.bar.hide(); self.hub.halt.setEnabled(False); self.update()
    def tell(self):
        if not self.working: return
        s = int(time.time() - self.token.start); w = self.windows.get(getattr(self, "current", "")); t = f"{self.doing}\n{s // 60}:{s % 60:02d}" + (f", {self.token.text}" if self.token.text else ""); self.hub.what.setText(t); w and w.work.what.setText(t)
    def flush(self):
        self.tell()
        if not self.text: return
        t = ""
        while self.text: t += self.text.popleft()
        if t.strip("\n"): self.hub.log.appendPlainText(t.strip("\n"))
        b = self.hub.log.verticalScrollBar(); b.setValue(b.maximum())
    def wait(self, f, *a, **k):
        """Run f in another thread and return its result; the windows keep answering."""
        out = {}; loop = QEventLoop(); token = self.token
        if token.stopped: raise Stopped("Stopped")
        def go():
            use(token)
            try: out["r"] = f(*a, **k)
            except BaseException as e: out["e"] = e; e.trace = traceback.format_exc()
        t = threading.Thread(target=go, daemon=True); t.start(); c = QTimer(); c.timeout.connect(lambda: None if t.is_alive() and not token.stopped else loop.quit()); c.start(20); loop.exec() if hasattr(loop, "exec") else loop.exec_(); c.stop()
        if token.stopped: raise Stopped("Stopped")
        if "e" in out: raise out["e"]
        return out["r"]
    def job(self, text, f, *a, quiet=False, **k):
        """One download or calculation. Returns None after a failure, which is explained in the open window, and after Stop."""
        if self.working: return None
        w = self.windows.get(getattr(self, "current", "")); self.begin(text); self.say(text)
        if w: w.lock(True)
        import inspect
        if "log" in inspect.signature(f).parameters: k["log"] = self.say
        try: return self.wait(f, *a, **k)
        except Stopped:
            if w: w.note.setText(f"<b>Stopped: {text[0].lower() + text[1:]}.</b> Try again, or choose another source.")
            return None
        except Exception as e:
            self.error = getattr(e, "trace", str(e)); known = isinstance(e, (ValueError, RuntimeError)); self.say(f"Failed: {e}" if known else self.error)
            if w and not quiet: w.note.setText(f"<b>{e if known else 'This step failed. The setup window shows the details.'}</b>")
            return None
        finally:
            self.end()
            if w: w.lock(False)
    # ---- the notebook, cell by cell
    def run(self):
        """Run the cells of the notebook with this setup, inside QGIS. Slow parts run outside the main thread."""
        if self.working: return False
        import vs3dt_tools as v; nb = json.loads((ROOT / "VS3DT_QGIS_Workflow.ipynb").read_text()); cells, head = [], ""
        for c in nb["cells"]:
            s = "".join(c["source"])
            if c["cell_type"] == "markdown": head = next((l.lstrip("# ") for l in s.split("\n") if l.startswith("## ")), head)
            else: cells.append((head, s))
        cells = [(h, s) for h, s in cells if not h.startswith(("13.", "14.", "15."))]; ns = {"__name__": "__main__", "iface": self.iface, "QgsProject": QgsProject}; self.begin("Preparing the run"); w = self.windows.get("model"); w and w.lock(True); old = sys.stdout; sys.stdout = Writer(self.text); ok = False; patched = []
        def patch(m, n): f = getattr(m, n); patched.append((m, n, f)); setattr(m, n, lambda *a, **k: self.wait(f, *a, **k) if threading.current_thread() is threading.main_thread() else f(*a, **k))
        try:
            for i, (h, s) in enumerate(cells):
                self.doing = h; self.token.text = ""; self.tell(); self.say("\n" + h); self.flush()
                if i == 0: s = s.replace("SETUP     = None", f"SETUP     = {self.state['name']!r}", 1); s = s.replace('VS3DT_DIR = "auto"', f"VS3DT_DIR = {str(ROOT)!r}", 1)
                exec(compile(s, f"notebook: {h}", "exec"), ns)
                if i == 1: [patch(ns["vv"].Mesh if m == "Mesh" else ns[m], n) for m, n in (("Mesh", "cell_mean"), ("Mesh", "faces"), ("ww", "drain_beds"), ("vs", "vegetation_maps"), ("vs", "surface_maps"), ("vs", "sample"), ("v", "save_raster"), ("v", "run"), ("vs", "soils"), ("vs", "year_before"), ("vs", "geology_cells"), ("ww", "read_dem"), ("ww", "delineate"), ("ww", "above"), ("hy", "read"), ("vn", "name"), ("vv", "make_voronoi"))]
            ok = True; self.say("\nThe run is complete. The figures are open and saved in " + str(ROOT / "runs" / self.state["name"] / "plots"))
        except Stopped: self.say("\nYou stopped the run."); w and w.note.setText("<b>You stopped the run.</b> The setup is saved: press Save and run to start again.")
        except Exception as e: self.error = traceback.format_exc(); self.say(f"\nThe run stopped: {e}\n\n{self.error[-1500:]}"); w and w.note.setText(f"<b>The run stopped: {e}</b>")
        finally:
            sys.stdout = old; [setattr(m, n, f) for m, n, f in patched]; self.end(); w and w.lock(False); self.flush(); self.namespace = ns
        if ok and w: w.note.setText("The run is complete. Its maps are in the group VS3DT " + self.state["name"] + ".")
        return ok
    def close(self):
        self.stop(); self.timer.stop(); [w.hide() for w in self.windows.values()]; self.hub.close()
        if self.marker is not None: self.canvas.scene().removeItem(self.marker); self.marker = None
        if self.tool is not None: self.canvas.unsetMapTool(self.tool)
