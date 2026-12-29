"""Several watersheds in one model area, on made-up land: python3 tests/several_outlets.py. A few seconds; needs numpy, scipy and shapely."""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import numpy as np, vs3dt_watershed as ww, vs3dt_names as vn
bad = []
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x); c or bad.append(t)
# three valleys side by side, 1 km wide, that fall to the south; the ridges between them are straight
c = 10.; nx, ny = 300, 200; x, y = (np.arange(nx) + .5) * c, (np.arange(ny) + .5) * c; X, Y = np.meshgrid(x, y); z = 50 + .01 * Y + .02 * np.abs((X % 1000) - 495); q = lambda *a, **k: ww.delineate(z, (0., 0.), c, *a, .05, 60., log=lambda *_: None, **k)
one = q((500, 105)); two = q((500, 105), more=[(1500, 105)]); ok("one watershed as before", len(one["outlets"]) == 1 and one["basin"].max() == 1 and (one["basin"] > 0).sum() == one["mask"].sum())
alone = q((1500, 105)); ok("the area of two is the sum of both", abs(two["area_km2"] - one["area_km2"] - alone["area_km2"]) < 1e-9 and two["boundary"].geom_type == "Polygon", f"{two['area_km2']:.3f} km2"); ok("each cell belongs to its own outlet", ((two["basin"] == 1) == one["mask"]).all() and ((two["basin"] == 2) == alone["mask"]).all())
ok("streams end at both outlets", all(min(np.hypot(*(np.array(l.coords[-1])[:2] - o)) for l in two["streams"]) < 1 for o in two["outlets"]) and len(two["streams"]) == len(one["streams"]) + len(alone["streams"]))
try: q((500, 105), more=[(2500, 105)]); ok("a watershed that does not touch is refused", False)
except ValueError as e: ok("a watershed that does not touch is refused", "does not touch" in str(e))
three = q((500, 105), more=[(2500, 105), (1500, 105)]); ok("with the one between them it is taken", len(three["outlets"]) == 3); up = q((500, 105), more=[(500, 1005)]); ok("a point upstream adds nothing", len(up["outlets"]) == 1 and up["area_km2"] == one["area_km2"]); dn = q((500, 1005), more=[(500, 105)]); ok("a point downstream takes the place of the first", len(dn["outlets"]) == 1 and dn["area_km2"] == one["area_km2"])
# the land surface of a grid: every stream falls to its own outlet
C = 50.; m = (nx * 10 // 50, ny * 10 // 50); n = m[0] * m[1]; xc, yc = (np.arange(m[0]) + .5) * C, (np.arange(m[1]) + .5) * C; at = lambda px, py: (np.asarray(py) // C).astype(int) * m[0] + (np.asarray(px) // C).astype(int); block = lambda a: a.reshape(m[1], 5, m[0], 5).mean((1, 3)); inside = block(two["mask"] * 1.) >= .5; top = np.where(inside, block(z), np.nan); g = np.arange(n).reshape(m[1], m[0]); L = np.r_[g[:, :-1].ravel(), g[:-1].ravel()], np.r_[g[:, 1:].ravel(), g[1:].ravel()]; L = (*L, np.full(len(L[0]), C), np.full(len(L[0]), C))
p = np.concatenate([np.array(l.coords) for l in two["streams"]]); s = np.zeros(n, bool); s[at(p[:, 0], p[:, 1])] = True; s &= inside.ravel(); B = two["basin"][(np.meshgrid(yc, xc, indexing="ij")[0] // c).astype(int), (np.meshgrid(yc, xc, indexing="ij")[1] // c).astype(int)].ravel(); O = [int(at(*o)) for o in two["outlets"]]; O = [o if inside.ravel()[o] else o + m[0] for o in O]
t, s2, A, h, I = ww.drain_beds(top, L, O, s.reshape(top.shape), np.ones(n), basin=B); down = I["down"]; end = []
for k in np.flatnonzero(s2.ravel()):
    v = [k]
    while v[-1] not in O and len(v) < n: v.append(int(down[v[-1]]))
    end.append(B[k] == B[v[-1]] and v[-1] in O and all(t.ravel()[b] < t.ravel()[a] for a, b in zip(v[:-1], v[1:])))
ok("beds fall to the outlet of their own watershed", all(end) and I["not_joined"] == 0, f"{len(end)} stream columns, slope {I['outlet_slope']:.4f}"); a = ww.drain_beds(top, L, O[0], s.reshape(top.shape), np.ones(n)); b = ww.drain_beds(top, L, [O[0]], s.reshape(top.shape), np.ones(n), basin=B); ok("one outlet, given either way, is the same", np.array_equal(a[0], b[0], equal_nan=True) and a[4]["outlet_slope"] == b[4]["outlet_slope"])
# save and read again
import tempfile
with tempfile.TemporaryDirectory() as d: ww.save_shed(d + "/w.npz", two, "k"); r = ww.load_shed(d + "/w.npz", "k"); ok("saved and read again", r["outlets"] == two["outlets"] and (r["basin"] == two["basin"]).all() and r["area_km2"] == two["area_km2"])
# names: the path that follows a line gets its name, a side stream does not
from shapely.geometry import LineString
import types, vs3dt_sources as vs; keep = vs.transform; vs.transform = lambda xy, a, b: np.array(xy, float)[:, :2]
S = [LineString([(0, 1000), (0, 500)]), LineString([(300, 1000), (30, 560), (0, 500)]), LineString([(0, 500), (0, 0)])]; f = dict(into=None, streams=[dict(name="Main Creek", gnis="1", lines=[[[20, 1000], [25, 0]]]), dict(name="Far River", gnis="2", lines=[[[900, 1000], [900, 0]]])]); N = vn.match(S, f, "x"); ok("names on the right streams", N == ["Main Creek", "", "Main Creek"], N)
w = dict(streams=S, outlet=(0., 0.), outlets=[(0., 0.)]); vn.put(w, f, "x", "My Creek"); ok("your own name takes the place of the official one", w["names"] == ["My Creek", "", "My Creek"] and w["official"] == "Main Creek" and w["stream"] == "My Creek"); vn.put(w, dict(streams=[], into="Big River"), "x"); ok("a stream without a name", w["stream"] == "Tributary of Big River" and w["names"] == [""] * 3); vs.transform = keep
ok("names for folders", vn.folder_name("Jack's Run (Upper) / São João") == "Jacks_Run_Upper_Sao_Joao", vn.folder_name("Jack's Run (Upper) / São João"))
print("ALL PASS" if not bad else f"FAILED: {bad}"); sys.exit(bool(bad))
