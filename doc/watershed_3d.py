"""3-D picture of a watershed model on a Voronoi grid: land surface, saturation of the top layer and streamflow.
python3 watershed_3d.py <run folder> <output.png> [output number] [height exaggeration] [title]
It draws only what the model wrote (model.vsb, model.vsu, por.bin) and the stream lines of data/watershed.gpkg."""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools")); import vs3dt_tools as v, geopandas as gpd

d = Path(sys.argv[1]); out = Path(sys.argv[2]); n = int(sys.argv[3]) if len(sys.argv) > 3 else -1; ex = float(sys.argv[4]) if len(sys.argv) > 4 else 120.; title = sys.argv[5] if len(sys.argv) > 5 else ""
AZ, EL = np.radians(207), np.radians(36)                         # the viewer stands in this direction, this high
SAT = LinearSegmentedColormap.from_list("sat", ["#b98a4e", "#dcbf87", "#efe4c4", "#b5d6dc", "#6fb1dc"]); NAVY = "#0b2a6b"; LOW = .4
r = v.Results(d / "model.vsb"); s = v.Surface(r); m = r.mesh; on = r.active[0]
sat = np.where(r.active, r.get("THETA", n) / np.fromfile(d / "por.bin", "<f8").reshape(r.shape), np.nan).clip(0, 1); q = np.abs(s.get("FLOW", n)) / 86400.
assert abs(r.times[n % len(r.times)] - s.times[n % len(s.times)]) < 1e-6
# heights at the corners of the cells: mean of the cells that meet there
f = np.concatenate(m.cells); own = np.repeat(np.arange(m.n), [len(c) for c in m.cells]); ok = on[own]; cnt = np.bincount(f[ok], minlength=len(m.vx))
Z = np.stack([np.bincount(f[ok], r.zb[k][own[ok]], minlength=len(m.vx)) for k in range(r.nz + 1)]) / np.maximum(cnt, 1)
x0, y0, z0 = m.x[on].mean(), m.y[on].mean(), np.nanmin(r.zb[0][on])
def view(x, y, z):                                               # screen position and distance toward the viewer
    X, Y, H = x - x0, y - y0, (z - z0) * ex; a = -X * np.sin(AZ) + Y * np.cos(AZ); b = X * np.cos(AZ) + Y * np.sin(AZ)
    return np.stack([a, H * np.cos(EL) - b * np.sin(EL)], -1) / 1000., b
light = np.array([-.45, .35, .82]); light /= np.linalg.norm(light); poly, col, dist = [], [], []
def shade(c, w): return np.clip(np.array(to_rgb(c)) * w, 0, 1)
for i in np.where(on)[0]:
    c = m.cells[i]; x, y, z = m.vx[c], m.vy[c], Z[0, c]; p, b = view(x, y, z); A = np.c_[x - x.mean(), y - y.mean()]; g = np.linalg.lstsq(A, (z - z.mean()) * ex, rcond=None)[0]
    nrm = np.array([-g[0], -g[1], 1.]); nrm /= np.linalg.norm(nrm); poly.append(p); col.append(shade(SAT((sat[0, i] - LOW) / (1 - LOW))[:3], .62 + .46 * max(nrm @ light, 0))); dist.append(b.mean())
edge = {}
for i in np.where(on)[0]:
    for a, b in zip(m.cells[i], np.roll(m.cells[i], -1)): edge.setdefault((min(a, b), max(a, b)), []).append(i)
white = set(); rim = [(e, o[0]) for e, o in edge.items() if len(o) == 1]
for (a, b), i in rim:                                            # the sides of the block, on the viewer's side only
    nx, ny = m.vy[b] - m.vy[a], m.vx[a] - m.vx[b]
    if nx * (m.vx[a] - m.x[i]) + ny * (m.vy[a] - m.y[i]) < 0: nx, ny = -nx, -ny
    t = nx * np.cos(AZ) + ny * np.sin(AZ)
    if t <= 0: continue
    xy = [a, b, b, a]; p, w = view(m.vx[xy], m.vy[xy], np.array([Z[-1, a], Z[-1, b], Z[-1, b] - 60, Z[-1, a] - 60])); poly.append(p); col.append(np.ones(3)); dist.append(w.mean() + 899); white.add(len(poly) - 1)     # hides what lies behind and below the block
    for k in range(r.nz):
        xy = [a, b, b, a]; p, w = view(m.vx[xy], m.vy[xy], np.array([Z[k, a], Z[k, b], Z[k + 1, b], Z[k + 1, a]])); poly.append(p); col.append(shade(SAT((sat[k, i] - LOW) / (1 - LOW))[:3], .68 + .2 * t / np.hypot(nx, ny))); dist.append(w.mean() + 900)
# streams: each piece takes the flow of its cell and lies on the land surface of the model
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
u = cnt > 0; xy = np.r_[np.c_[m.vx[u], m.vy[u]], np.c_[m.x[on], m.y[on]]]; h = np.r_[Z[0, u], r.zb[0][on]]; top = LinearNDInterpolator(xy, h); near = NearestNDInterpolator(xy, h)
A = []
for g in gpd.read_file(d / "data/watershed.gpkg", layer="streams").geometry:
    for part in getattr(g, "geoms", [g]):
        c = np.array(part.coords)[:, :2]; L = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
        if L[-1] > 0: t = np.linspace(0, L[-1], max(2, int(L[-1] / 250) + 1)); c = np.c_[np.interp(t, L, c[:, 0]), np.interp(t, L, c[:, 1])]; A.append(np.c_[c[:-1], c[1:]])
A = np.concatenate(A); mid = (A[:, :2] + A[:, 2:]) / 2; cell = m.locate(mid[:, 0], mid[:, 1]); keep = cell >= 0; keep[keep] &= on[cell[keep]]; A, cell = A[keep], cell[keep]
F = q[cell]
# a cell can hold a river and its small side streams: each takes the share of the flow that its drained area has of the largest in the cell
z = np.load(d / "data/watershed.npz", allow_pickle=True); X, Y, D = z["x"], z["y"], z["drained_km2"]; mid = mid[keep]
iy = np.abs(Y[:, None] - mid[:, 1]).argmin(0) if len(Y) * len(mid) < 4e8 else 0; ix = np.rint((mid[:, 0] - X[0]) / (X[1] - X[0])).astype(int).clip(0, len(X) - 1)
a = np.array([np.nanmax(D[max(j - 1, 0):j + 2, max(i - 1, 0):i + 2]) for j, i in zip(iy, ix)]); most = np.zeros(m.n); np.maximum.at(most, cell, a); F = F * a / np.maximum(most[cell], 1e-9)
big = (a > 5) & (F > .02); cell = cell[big]; A, F = A[big], F[big]
def ht(p): z = top(p); return np.where(np.isfinite(z), z, near(p))
P0, b0 = view(A[:, 0], A[:, 1], ht(A[:, :2])); P1, b1 = view(A[:, 2], A[:, 3], ht(A[:, 2:])); W = lambda F: .07 + .085 * np.sqrt(F)      # width on the page, km
t = P1 - P0; ln = np.maximum(np.hypot(*t.T), 1e-9); t = t / ln[:, None]; nn = np.c_[-t[:, 1], t[:, 0]] * W(F)[:, None] / 2; e = t * W(F)[:, None] * .3
c0, c1 = m.locate(A[:, 0], A[:, 1]), m.locate(A[:, 2], A[:, 3]); vb = lambda c: np.where((c >= 0) & on[c], view(m.x[c], m.y[c], z0)[1], -1e9)
own_b = np.maximum(np.maximum(vb(c0), vb(c1)), vb(cell)) + 700                                  # just in front of the cells that it crosses
for k in range(len(F)): poly.append(np.array([P0[k] - e[k] + nn[k], P1[k] + e[k] + nn[k], P1[k] + e[k] - nn[k], P0[k] - e[k] - nn[k]])); col.append(np.array(to_rgb(NAVY))); dist.append(own_b[k] + 1)
order = np.argsort(dist); nc = int(on.sum())
fig, ax = plt.subplots(figsize=(10, 4.7)); fig.subplots_adjust(0, .17, 1, 1)
edges = [(1, 1, 1, 1) if k in white else (0, 0, 0, .16) if k < nc else (0, 0, 0, .10) for k in range(len(poly) - len(F))] + [tuple(to_rgb(NAVY)) + (1,)] * len(F)
ax.add_collection(PolyCollection([poly[k] for k in order], facecolors=[col[k] for k in order], edgecolors=[edges[k] for k in order], linewidths=[.25 if k < len(poly) - len(F) else 0 for k in order]))
o = np.vstack([p for k, p in enumerate(poly) if k not in white]); ax.set(xlim=(o[:, 0].min() - 2, o[:, 0].max() + 2), ylim=(o[:, 1].min() - 1, o[:, 1].max() + 1), aspect="equal"); ax.axis("off")
ink = "#222222"
if title: fig.text(.5, .965, title, ha="center", va="top", size=13, color=ink)
cx = fig.add_axes((.06, .085, .30, .026)); cb = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(100 * LOW, 100), SAT), cax=cx, orientation="horizontal", extend="min"); cb.outline.set_visible(False); cx.tick_params(labelsize=9, colors=ink, length=0); cx.set_title("Saturation of the soil, percent", size=10, color=ink, loc="left", pad=5)
w = fig.get_size_inches()[0] * 72 * ax.get_position().width / np.ptp(ax.get_xlim()); w = min(w, fig.get_size_inches()[1] * 72 * ax.get_position().height / np.ptp(ax.get_ylim()))
lv = [x for x in (.2, 1, 10, 40) if x <= 1.1 * F.max()]; fig.legend([Line2D([], [], color=NAVY, lw=W(x) * w) for x in lv], [f"{x:g}" for x in lv], title="Streamflow, m³/s", ncols=len(lv), loc="lower left", bbox_to_anchor=(.43, .022), frameon=False, fontsize=9, title_fontsize=10, alignment="left", handlelength=2.2)
# distances: north arrow and a scale along the page (true for lines across the view)
bx = fig.add_axes((.80, .035, .16, .09)); bx.axis("off"); bx.set(xlim=(0, 1), ylim=(0, 1)); u = 10 * w / 72 / fig.get_size_inches()[0] / .16
bx.plot([0, u], [.45, .45], color=ink, lw=2); bx.text(u / 2, .3, "10 km across", ha="center", va="top", size=9, color=ink); bx.text(0, .75, f"Heights × {ex:g}", size=9, color=ink)
N = np.array([np.cos(AZ), -np.sin(AZ) * np.sin(EL)]); N = N / np.hypot(*N) * 4; o = np.array([ax.get_xlim()[1] - 8, ax.get_ylim()[1] - 5]); ax.annotate("", o + N, o, arrowprops=dict(arrowstyle="-|>", color=ink, lw=1.4)); ax.text(*(o + N * 1.35), "N", ha="center", va="center", size=11, color=ink)
fig.savefig(out, dpi=220); print(f"{out}: time {r.times[n % len(r.times)]:g}, {nc} columns, mean saturation {np.nanmean(sat[0]):.3f}, share above 99 % {np.nanmean(sat[0][on] > .99):.3f}, largest flow {np.nanmax(q):.1f} m3/s, land {np.nanmin(r.zb[0][on]):.1f} to {np.nanmax(r.zb[0][on]):.1f} m")
