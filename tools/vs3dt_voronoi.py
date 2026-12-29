"""Voronoi grids for VS3DT: make them from a boundary and stream lines, write and read them, and look cells up by position.

Arrays on a Voronoi grid are ordered [layer k, cell i]; k = 0 is the top layer. Making a grid needs scipy and shapely (both in QGIS).
"""
from pathlib import Path
import numpy as np

class Mesh:
    """Plan view of a Voronoi grid: x, y = cell points; vx, vy = vertices; cells = vertex numbers (from 0) of every cell."""
    def __init__(self, x, y, vx, vy, cells):
        self.x, self.y, self.vx, self.vy = (np.asarray(a, float) for a in (x, y, vx, vy)); self.cells = [np.asarray(c, int) for c in cells]; self.n = len(self.cells)
        m = max(map(len, self.cells)); p = np.array([np.r_[c, np.full(m - len(c), c[-1])] for c in self.cells])        # short cells repeat their last corner
        self.px, self.py = self.vx[p], self.vy[p]; qx, qy = np.roll(self.px, -1, 1), np.roll(self.py, -1, 1)
        s = ((self.px - self.x[:, None]) * (qy - self.y[:, None]) - (qx - self.x[:, None]) * (self.py - self.y[:, None])).sum(1) / 2
        self.area, self.sign, self._tree = np.abs(s), np.sign(s), None; self._seen = {}
    @property
    def bounds(self): return self.vx.min(), self.vy.min(), self.vx.max(), self.vy.max()
    def polygons(self): return [np.c_[self.vx[c], self.vy[c]] for c in self.cells]
    def locate(self, x, y):
        """Cell that holds each point, or -1 outside the grid."""
        from scipy.spatial import cKDTree
        if self._tree is None: self._tree = cKDTree(np.c_[self.x, self.y])
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float)); sh = x.shape; x, y = x.ravel(), y.ravel(); out = np.full(len(x), -1); todo = np.arange(len(x))
        near = self._tree.query(np.c_[x, y], min(4, self.n))[1].reshape(len(x), -1); tol = 1e-9 * max(np.ptp(self.vx), np.ptp(self.vy)) ** 2
        for q in range(near.shape[1]):
            if not len(todo): break
            c = near[todo, q]; ax, ay = self.px[c], self.py[c]; bx, by = np.roll(ax, -1, 1), np.roll(ay, -1, 1)
            inside = (((bx - ax) * (y[todo, None] - ay) - (by - ay) * (x[todo, None] - ax)) * self.sign[c, None] >= -tol).all(1)
            out[todo[inside]] = c[inside]; todo = todo[~inside]
        return out.reshape(sh)
    def cell_mean(self, a, x, y):
        """Mean over each cell of a raster a[j, i] (or a stack [..., j, i]) with cell centres x and y; cells with no raster point take the nearest one."""
        a = np.asarray(a, float); x, y = np.asarray(x, float), np.asarray(y, float); X, Y = np.meshgrid(x, y); k = hash((x.tobytes(), y.tobytes()))
        if k not in self._seen: self._seen[k] = [self.locate(X, Y), None]        # maps of the same size need this only once
        s = self._seen[k]
        if a.ndim > 2: return np.array([self._mean(q, X, Y, s) for q in a.reshape(-1, *a.shape[-2:])]).reshape(*a.shape[:-2], self.n)
        return self._mean(a, X, Y, s)
    def _mean(self, a, X, Y, seen):
        c = seen[0]
        ok = (c >= 0) & np.isfinite(a)
        n = np.bincount(c[ok], minlength=self.n); s = np.bincount(c[ok], a[ok], self.n); out = np.where(n > 0, s / np.maximum(n, 1), np.nan); hole = np.where(n == 0)[0]
        if len(hole):
            from scipy.spatial import cKDTree
            g = np.isfinite(a)
            if g.all(): seen[1] = seen[1] or cKDTree(np.c_[X.ravel(), Y.ravel()]); t = seen[1]
            else: t = cKDTree(np.c_[X[g], Y[g]])
            out[hole] = a[g][t.query(np.c_[self.x[hole], self.y[hole]])[1]]
        return out
    def faces(self):
        """(cell a, cell b, width, distance between points) of every shared edge."""
        e = {}; F = []
        for i, c in enumerate(self.cells):
            for p, q in zip(c, np.roll(c, -1)):
                k = (min(p, q), max(p, q))
                if k in e: F.append((e.pop(k), i, np.hypot(self.vx[p] - self.vx[q], self.vy[p] - self.vy[q])))
                else: e[k] = i
        a, b, w = map(np.array, zip(*F)); return a, b, w, np.hypot(self.x[a] - self.x[b], self.y[a] - self.y[b])

def write_voronoi(path, m):
    """Write the grid file that &grid voronoi_file names (cell lines as in the CELL2D block of MODFLOW 6). Returns the file name."""
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True); L = [f"{m.n} {len(m.vx)}"]
    L += [f"{i + 1} {x!r} {y!r}" for i, (x, y) in enumerate(zip(m.vx.tolist(), m.vy.tolist()))]
    L += [f"{i + 1} {x!r} {y!r} {len(c)} " + " ".join(str(q + 1) for q in c.tolist()) for i, (x, y, c) in enumerate(zip(m.x.tolist(), m.y.tolist(), m.cells))]
    path.write_text("\n".join(L) + "\n"); return path.name

def read_voronoi(path):
    with open(path) as f:
        n, nv = map(int, f.readline().split()[:2]); v = np.array([f.readline().split()[1:3] for _ in range(nv)], float); c = [f.readline().split() for _ in range(n)]
    return Mesh([q[1] for q in c], [q[2] for q in c], v[:, 0], v[:, 1], [np.array(q[4:4 + int(q[3])], int) - 1 for q in c])

def _clip(pts, poly):
    """Voronoi cells of the points cut at the boundary, as one Mesh. Cells cut into pieces keep the piece with their point."""
    import shapely
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import Voronoi, cKDTree
    from shapely.geometry import Point, Polygon
    x0, y0, x1, y1 = poly.bounds; L = 5 * max(x1 - x0, y1 - y0); mx, my = (x0 + x1) / 2, (y0 + y1) / 2
    off = np.array([mx, my]); t = np.linspace(0, 2 * np.pi, 17)[:-1]; V = Voronoi(np.r_[pts - off, L * np.c_[np.cos(t), np.sin(t)]])      # a far ring closes the outer cells
    shapely.prepare(poly); n = len(pts); reg = [V.regions[V.point_region[i]] for i in range(n)]; shape = shapely.polygons([shapely.linearrings(V.vertices[r] + off) for r in reg])
    cut = ~shapely.contains(poly, shape); rings = []
    for i in range(n):
        g = shape[i]
        if cut[i]:
            g = g.intersection(poly)
            if g.geom_type != "Polygon": q = [p for p in getattr(g, "geoms", []) if p.geom_type == "Polygon"]; g = min(q, key=lambda p: p.distance(Point(pts[i])))
            if len(g.interiors): g = Polygon(g.exterior)
        c = np.array(g.exterior.coords)[:-1]; rings.append(c)
    allp = np.concatenate(rings); sz = np.sqrt(poly.area / n); pairs = cKDTree(allp - off).query_pairs(1e-6 * sz, output_type="ndarray")           # join corners that differ by round-off
    lab = connected_components(coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(allp),) * 2), directed=False)[1]
    u, first, inv = np.unique(lab, return_index=True, return_inverse=True); cells = []; p = 0
    for c in rings:
        q = inv[p:p + len(c)]; p += len(c); cells.append(q[q != np.roll(q, 1)])
    return Mesh(pts[:, 0], pts[:, 1], allp[first, 0], allp[first, 1], cells)

def make_voronoi(boundary, lines=(), near=20.0, far=60.0, growth=0.15, smooth=8, points=(), seed=1, log=print):
    """Voronoi grid inside a boundary (a shapely Polygon or a list of (x, y)).

    Cells are about `near` wide along the lines (streams, trenches; each a list of (x, y) or a LineString) and grow by `growth`
    metres per metre of distance to at most `far`. Cell points stand on the lines, so one row of cells follows each line.
    points = places that must be a cell point, such as wells. Returns (mesh, on_line), on_line being True for cells on a line."""
    from scipy.spatial import cKDTree
    from shapely.geometry import LineString, Polygon
    import shapely
    poly = boundary if hasattr(boundary, "exterior") else Polygon(boundary)
    if not poly.is_valid: poly = poly.buffer(0)
    if poly.geom_type != "Polygon": poly = max(poly.geoms, key=lambda g: g.area)
    x0, y0, x1, y1 = poly.bounds; O = np.array([x0, y0]); rng = np.random.default_rng(seed); fixed, keep = [], []
    inside = shapely.contains_xy
    def add(p, d, on):
        if not inside(poly, *p) or (fixed and min(np.hypot(p[0] - q[0], p[1] - q[1]) for q in fixed[-400:]) < d): return
        if len(fixed) > 400 and np.hypot(*(np.array(fixed) - p).T).min() < d: return
        fixed.append(tuple(p)); keep.append(on)
    for p in points: add(p, 1e-6 * near, False)
    for l in lines:
        l = l if hasattr(l, "interpolate") else LineString(l); m = max(1, int(round(l.length / near)))
        for s in (np.arange(m + 1) / m) * l.length: q = l.interpolate(s); add((q.x, q.y), .65 * near, True)
    F = np.array(fixed).reshape(-1, 2); on = np.array(keep, bool); T = cKDTree(F[on]) if on.any() else None
    size = lambda p: np.minimum(far, near + growth * T.query(p)[0]) if T is not None else np.full(len(p), float(far))
    h = .45 * (near if T is not None else far); X, Y = np.meshgrid(np.arange(x0, x1 + h, h), np.arange(y0, y1 + h, h)); C = np.c_[X.ravel(), Y.ravel()] + rng.uniform(-.4 * h, .4 * h, (X.size, 2))
    C = C[inside(poly, C[:, 0], C[:, 1])]; C = C[rng.permutation(len(C))]; free = np.ones(len(C), bool); K = cKDTree(C)
    if len(F):
        for q in K.query_ball_point(F, .8 * size(F)): free[q] = False
    S = .8 * size(C); new = []
    for i in range(len(C)):
        if free[i]: new.append(C[i]); free[K.query_ball_point(C[i], S[i])] = False
    P = np.concatenate([F, np.array(new).reshape(-1, 2)]); nf = len(F)
    for _ in range(smooth):                                                          # move the free points to the middle of their cells
        m = _clip(P, poly); qx, qy = np.roll(m.px, -1, 1), np.roll(m.py, -1, 1); a = (m.px - m.x[:, None]) * (qy - m.y[:, None]) - (qx - m.x[:, None]) * (m.py - m.y[:, None])
        cx = m.x + (a * (m.px + qx - 2 * m.x[:, None])).sum(1) / (3 * a.sum(1)); cy = m.y + (a * (m.py + qy - 2 * m.y[:, None])).sum(1) / (3 * a.sum(1)); q = np.c_[cx, cy]; ok = inside(poly, cx, cy); ok[:nf] = False; P[ok] = q[ok]
    m = _clip(P, poly); flag = np.zeros(len(P), bool); flag[:nf] = on; lost = 1 - m.area.sum() / poly.area
    log(f"Voronoi grid: {m.n:,} cells of {m.area.min():.3g} to {m.area.max():.3g} square units, {flag.sum()} on the lines" + (f"; {100 * lost:.2f}% of the area was cut off" if lost > 1e-4 else ""))
    return m, flag
