"""Voids in the unit cell (as in Mercury / PLATON SOLV), on a periodic grid.

1. Every symmetry copy of every atom in the cell gets a sphere of its van der Waals radius.
2. A probe sphere (default 1.2 Å) may sit where its centre is at least r_vdW + probe from every atom:
   those centres are the *solvent-accessible* volume.
3. Everything the probe can touch (the accessible centres widened by the probe radius) is the
   *contact-surface* volume – the void volume Mercury and PLATON usually report.
The surface for display is made with marching tetrahedra (no extra packages)."""
import math

import numpy as np

from .elements import vdw_radius

CONTACT = 'Contact surface'
ACCESSIBLE = 'Solvent accessible'


def cell_atoms(struct, excluded=()):
    """Fractional coordinates (wrapped into [0, 1)) and elements of every atom in the unit cell."""
    F = np.array([a.frac for a in struct.atoms], float)
    el = [a.element for a in struct.atoms]
    keep = np.array([a.label not in set(excluded) for a in struct.atoms], bool)
    out_f, out_e, seen = [], [], set()
    ops = struct.symops or [(np.eye(3), np.zeros(3))]
    for R, t in ops:
        img = F @ np.asarray(R).T + np.asarray(t)
        img -= np.floor(img + 1e-6)
        for j in np.flatnonzero(keep):
            key = (j, tuple(np.round(img[j] % 1.0, 3)))
            if key in seen:
                continue
            seen.add(key)
            out_f.append(img[j])
            out_e.append(el[j])
    return np.array(out_f).reshape(-1, 3), out_e


def compute_voids(struct, probe=1.2, grid=0.3, excluded=(), progress=None, cancel=None):
    """Returns dict(contact, accessible (Å³), cell (Å³), percent_contact, percent_accessible,
    shape, field) – field: 1 inside the contact-surface void, smoothed for the surface."""
    progress = progress or (lambda f, m='': None)
    A = struct.cell.A
    V_cell = abs(float(np.linalg.det(A)))
    lengths = np.linalg.norm(A, axis=0)
    n = np.maximum(np.ceil(lengths / grid).astype(int), 4)
    frac, els = cell_atoms(struct, excluded)
    radii = np.array([vdw_radius(e) for e in els])
    clear = np.full(tuple(n), 99.0, np.float32)          # distance to the nearest vdW surface
    Ainv = np.linalg.inv(A)
    recip = np.linalg.norm(Ainv, axis=1)                   # fractional half-width per Å along a, b, c
    axes = [np.arange(k) / k for k in n]
    for ia, (f, r) in enumerate(zip(frac, radii)):
        if cancel is not None and cancel.is_set():
            raise RuntimeError('Void calculation cancelled')
        if ia % 200 == 0:
            progress(0.05 + 0.6 * ia / max(len(frac), 1), f'Voids: atoms {ia}/{len(frac)} …')
        cut = r + probe + 0.5 * grid
        idx = []
        for d in range(3):
            lo = int(math.floor((f[d] - cut * recip[d]) * n[d]))
            hi = int(math.ceil((f[d] + cut * recip[d]) * n[d]))
            idx.append(np.arange(lo, hi + 1))
        ga, gb, gc = np.meshgrid(*[i / n[d] for d, i in enumerate(idx)], indexing='ij')
        disp = np.stack([ga - f[0], gb - f[1], gc - f[2]], -1) @ A.T
        dist = np.sqrt((disp * disp).sum(-1)) - r
        wa, wb, wc = [np.mod(i, n[d]) for d, i in enumerate(idx)]
        sub = clear[np.ix_(wa, wb, wc)]
        np.minimum(sub, dist.astype(np.float32), out=sub)
        clear[np.ix_(wa, wb, wc)] = sub
    del axes
    progress(0.7, 'Voids: probe …')
    accessible = clear > probe                             # allowed probe centres
    # widen the accessible region by the probe radius: periodic convolution with a ball (FFT)
    kr = [int(math.ceil(probe * recip[d] * n[d])) + 1 for d in range(3)]
    offs = np.stack(np.meshgrid(*[np.arange(-k, k + 1) for k in kr], indexing='ij'), -1).reshape(-1, 3)
    cart = (offs / n) @ A.T
    ball = offs[(cart * cart).sum(1) <= probe * probe]
    kern = np.zeros(tuple(n), np.float32)
    kern[tuple(np.mod(ball, n).T)] = 1.0
    conv = np.fft.irfftn(np.fft.rfftn(accessible.astype(np.float32)) * np.fft.rfftn(kern), s=tuple(n))
    contact = (conv > 0.5) & (clear > 0)
    progress(0.85, 'Voids: volumes …')
    dv = V_cell / float(np.prod(n))
    res = dict(contact=float(contact.sum() * dv), accessible=float(accessible.sum() * dv), cell=V_cell,
               shape=tuple(int(k) for k in n), probe=probe, grid=grid, n_atoms=len(frac))
    res['percent_contact'] = 100.0 * res['contact'] / V_cell
    res['percent_accessible'] = 100.0 * res['accessible'] / V_cell
    res['masks'] = {CONTACT: contact, ACCESSIBLE: accessible}
    return res


def _smooth_periodic(mask, sigma=0.8):
    """Gaussian smoothing (grid units) with periodic boundaries, via FFT."""
    n = mask.shape
    freq = np.meshgrid(*[np.fft.fftfreq(k) for k in n[:2]] + [np.fft.rfftfreq(n[2])], indexing='ij')
    g = np.exp(-2 * (np.pi * sigma) ** 2 * sum(f * f for f in freq))
    return np.fft.irfftn(np.fft.rfftn(mask.astype(np.float32)) * g, s=n)


# marching tetrahedra: cube corners and the 6 tetrahedra sharing the main diagonal 0-6
_CORNERS = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
_TETS = np.array([[0, 5, 1, 6], [0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6]])


def _tables():
    """For each inside-pattern of a tetrahedron (4 bits): triangles as triples of vertex pairs."""
    tab = {}
    for code in range(16):
        ins = [k for k in range(4) if code >> k & 1]
        out = [k for k in range(4) if not code >> k & 1]
        if len(ins) in (0, 4):
            tab[code] = []
        elif len(ins) == 1:
            k = ins[0]
            tab[code] = [[(k, o) for o in out]]
        elif len(ins) == 3:
            k = out[0]
            tab[code] = [[(i, k) for i in ins]]
        else:
            i, j = ins
            k, l_ = out
            tab[code] = [[(i, k), (i, l_), (j, l_)], [(i, k), (j, l_), (j, k)]]
    return tab


_TAB = _tables()


def surface_mesh(mask, A, level=0.5, sigma=0.8, max_tris=800000):
    """Triangle mesh of the region `mask` inside one unit cell: (vertices (k*3, 3) Cartesian Å,
    normals (k*3, 3), faces (k, 3)). Surfaces are cut at the cell faces, as in Mercury."""
    f = _smooth_periodic(mask, sigma)
    n = np.array(f.shape, float)
    fe = np.pad(f, ((0, 1), (0, 1), (0, 1)), mode='wrap')            # closes the cell at x = 1
    gx, gy, gz = np.gradient(fe)
    inside = fe > level
    any_in = np.zeros(tuple(int(k) for k in n), bool)
    all_in = np.ones(tuple(int(k) for k in n), bool)
    for c in _CORNERS:
        s = inside[c[0]:c[0] + int(n[0]), c[1]:c[1] + int(n[1]), c[2]:c[2] + int(n[2])]
        any_in |= s
        all_in &= s
    cubes = np.argwhere(any_in & ~all_in)                              # cubes the surface passes
    if len(cubes) == 0:
        return np.zeros((0, 3)), np.zeros((0, 3)), np.zeros((0, 3), np.int64)
    tris_p, tris_n = [], []
    for tet in _TETS:
        corner = cubes[:, None, :] + _CORNERS[tet][None, :, :]                 # (c, 4, 3)
        ci = tuple(corner.reshape(-1, 3).T)
        val = fe[ci].reshape(-1, 4)
        grad = np.stack([gx[ci], gy[ci], gz[ci]], -1).reshape(-1, 4, 3)
        code = (val > level).astype(int) @ (1 << np.arange(4))
        for cval in np.unique(code):
            for tri in _TAB[int(cval)]:
                sel = np.flatnonzero(code == cval)
                pv, nv = [], []
                for a, b in tri:
                    va, vb = val[sel, a], val[sel, b]
                    den = np.where(np.abs(vb - va) < 1e-9, 1e-9, vb - va)
                    tt = np.clip((level - va) / den, 0, 1)[:, None]
                    pv.append(corner[sel, a] + tt * (corner[sel, b] - corner[sel, a]))
                    nv.append(grad[sel, a] + tt * (grad[sel, b] - grad[sel, a]))
                tris_p.append(np.stack(pv, 1))
                tris_n.append(np.stack(nv, 1))
    TP = np.concatenate(tris_p)[:max_tris]                                     # (k, 3, 3) grid units
    TN = np.concatenate(tris_n)[:max_tris]
    V = (TP.reshape(-1, 3) / n) @ A.T                                          # fractional -> Cartesian
    # gradient in grid units -> Cartesian direction (metric of a non-orthogonal cell)
    G = TN.reshape(-1, 3) * n
    Nc = -(G @ np.linalg.inv(A))                                               # points out of the void
    Nc /= np.maximum(np.linalg.norm(Nc, axis=1, keepdims=True), 1e-12)
    F = np.arange(len(V)).reshape(-1, 3)
    return V, Nc, F
