"""strain_pdf.py — Bond-strain maps, pair histograms (PDF), and powder Debye for nanocrystals.

Product for Kusová XRD: correlate Scherrer size with the radial strain field on relaxed NCs.
Plot layout (2×2)::

    XY ortho (+H) | PDF
    3D equal+H    | XRD

Hydrogens are drawn: surface H steric clashes (esp. {100}) are the strain driver we care about.
Overlay styles include silyl111 / silyl111_fuse for the passivation gallery
(tests/tSiNCs/OUT_passivation_strain/).
"""
from __future__ import annotations

import numpy as np

# Diamond Fd-3m: nn = a·√3/4. CIF Si-sym a=5.44370237 Å; C diamond ~3.5668 Å.
BULK_NN = {14: 5.44370237 * np.sqrt(3.0) / 4.0, 6: 3.5668 * np.sqrt(3.0) / 4.0}  # Si 2.357 Å, C 1.545 Å
BULK_Q = {  # Si, a=5.431 Å (common XRD reference); close enough for guide lines
    "111": 2.0 * np.pi * np.sqrt(3) / 5.431,
    "220": 2.0 * np.pi * np.sqrt(8) / 5.431,
    "311": 2.0 * np.pi * np.sqrt(11) / 5.431,
    "400": 2.0 * np.pi * np.sqrt(16) / 5.431,
}


def heavy_bonds(bonds_ij: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """Keep only bonds between Z>1 atoms. bonds_ij: (M,2) int."""
    bij = np.asarray(bonds_ij, dtype=np.int32).reshape(-1, 2)
    Z = np.asarray(Z, dtype=np.int32).reshape(-1)
    m = (Z[bij[:, 0]] > 1) & (Z[bij[:, 1]] > 1)
    out = bij[m]
    if out.shape[0] == 0:
        raise ValueError("heavy_bonds: no heavy–heavy bonds")
    return out


def bond_strain(pos: np.ndarray, bonds_ij: np.ndarray, Z: np.ndarray, l0: float | None = None) -> dict:
    """Per heavy–heavy bond length and relative strain δ = (ℓ − ℓ₀)/ℓ₀ vs bulk nn."""
    pos = np.asarray(pos, dtype=np.float64).reshape(-1, 3)
    bij = heavy_bonds(bonds_ij, Z)
    Z = np.asarray(Z, dtype=np.int32)
    dvec = pos[bij[:, 1]] - pos[bij[:, 0]]
    ell = np.sqrt((dvec * dvec).sum(axis=1))
    Zh = int(Z[bij[0, 0]])
    if l0 is None:
        if Zh not in BULK_NN:
            raise KeyError(f"bond_strain: no bulk nn for Z={Zh}")
        l0 = float(BULK_NN[Zh])
    delta = (ell - l0) / l0
    mid = 0.5 * (pos[bij[:, 0]] + pos[bij[:, 1]])
    r_com = pos[Z > 1].mean(axis=0)
    r_mid = np.sqrt(((mid - r_com) ** 2).sum(axis=1))
    return dict(bonds_ij=bij, ell=ell, delta=delta, mid=mid, r_mid=r_mid, l0=float(l0), Z_heavy=Zh,
                delta_mean=float(delta.mean()), delta_std=float(delta.std()),
                delta_min=float(delta.min()), delta_max=float(delta.max()))


def pair_histogram_XX(pos: np.ndarray, Z: np.ndarray, Zx: int, r_max: float | None = None, dr: float = 0.02) -> dict:
    """All-pair distance histogram for element Zx (PDF channel that dominates XRD)."""
    pos = np.asarray(pos, dtype=np.float64)
    Z = np.asarray(Z, dtype=np.int32)
    ix = np.where(Z == Zx)[0]
    if ix.size < 2:
        raise ValueError(f"pair_histogram_XX: need ≥2 atoms with Z={Zx}")
    p = pos[ix]
    n = p.shape[0]
    ii, jj = np.triu_indices(n, k=1)
    r = np.sqrt(((p[ii] - p[jj]) ** 2).sum(axis=1))
    if r_max is None:
        r_max = float(r.max()) + 4.0 * dr
    n_bins = int(np.ceil(r_max / dr))
    hist, edges = np.histogram(r, bins=n_bins, range=(0.0, n_bins * dr))
    r_c = 0.5 * (edges[:-1] + edges[1:])
    # finite-cluster pair density (not bulk g(r)); still useful for Bragg shell peaks
    shell = 4.0 * np.pi * r_c**2 * dr
    g = hist.astype(np.float64) / np.maximum(shell, 1e-30) / float(n)
    return dict(hist=hist.astype(np.float64), edges=edges, r_c=r_c, g=g, r=r, n_X=n, r_max=float(edges[-1]), dr=dr)


def debye_I_numpy(pos: np.ndarray, Z: np.ndarray, Q: np.ndarray, r_max: float | None = None, dr: float = 0.02) -> dict:
    """Static Debye I(Q) via partial pair histograms (CPU). Returns I and I/N_heavy."""
    from .form_factors import get_form_factor_table
    pos = np.asarray(pos, dtype=np.float64)
    Z = np.asarray(Z, dtype=np.int32)
    Q = np.asarray(Q, dtype=np.float64)
    unique_Z = np.unique(Z)
    n_sp = len(unique_Z)
    Z_to_idx = {int(z): i for i, z in enumerate(unique_Z)}
    idx = np.array([Z_to_idx[int(z)] for z in Z], dtype=np.int32)
    n = pos.shape[0]
    ii, jj = np.triu_indices(n, k=1)
    r = np.sqrt(((pos[ii] - pos[jj]) ** 2).sum(axis=1))
    if r_max is None:
        r_max = float(r.max()) + 4.0 * dr
    n_bins = int(np.ceil(r_max / dr))
    ia, ib = idx[ii], idx[jj]
    a = np.minimum(ia, ib)
    b = np.maximum(ia, ib)
    t = a * n_sp - a * (a - 1) // 2 + (b - a)
    bins = np.clip((r / dr).astype(np.int32), 0, n_bins - 1)
    n_pair = n_sp * (n_sp + 1) // 2
    hist = np.zeros((n_pair, n_bins), dtype=np.float64)
    np.add.at(hist, (t, bins), 1.0)
    r_c = (np.arange(n_bins) + 0.5) * dr
    ff = get_form_factor_table(unique_Z, Q.astype(np.float32)).astype(np.float64)
    counts = np.bincount(idx, minlength=n_sp).astype(np.float64)
    I = (counts[:, None] * (ff ** 2)).sum(axis=0)
    qr = Q[:, None] * r_c[None, :]
    sinc = np.ones_like(qr)
    m = qr > 1e-12
    sinc[m] = np.sin(qr[m]) / qr[m]
    tp = 0
    for ai in range(n_sp):
        for bi in range(ai, n_sp):
            I += 2.0 * ff[ai] * ff[bi] * hist[tp].dot(sinc.T)
            tp += 1
    n_heavy = int(np.sum(Z > 1))
    return dict(Q=Q, I=I, I_n=I / max(n_heavy, 1), hist=hist, r_c=r_c, unique_Z=unique_Z, n_heavy=n_heavy)


def debye_I(pos: np.ndarray, Z: np.ndarray, Q: np.ndarray, r_max: float | None = None, dr: float = 0.02, prefer_gpu: bool = True) -> dict:
    """Debye I(Q); GPU via XRDDebye when available, else numpy."""
    if prefer_gpu:
        try:
            from .debye_histogram import XRDDebye
            from .form_factors import get_form_factor_table
            unique_Z = np.unique(Z)
            Z_to_idx = {int(z): i for i, z in enumerate(unique_Z)}
            elem_idx = np.array([Z_to_idx[int(z)] for z in Z], dtype=np.float32)
            atoms = np.column_stack([np.asarray(pos, dtype=np.float32), elem_idx]).astype(np.float32)
            if r_max is None:
                # diameter estimate
                p = np.asarray(pos, dtype=np.float64)
                r_max = float(np.linalg.norm(p.max(0) - p.min(0))) + 2.0
            engine = XRDDebye(preferred_vendor="nvidia")
            hist, bin_edges = engine.compute_histogram(atoms, r_max=float(r_max), dr=dr)
            Q32 = np.asarray(Q, dtype=np.float32)
            ff = get_form_factor_table(unique_Z, Q32)
            I = engine.compute_spectrum(hist, bin_edges, Q32, ff, unique_Z).astype(np.float64)
            counts = np.bincount(elem_idx.astype(np.int32), minlength=len(unique_Z)).astype(np.float64)
            I = I + (counts[:, None] * (ff.astype(np.float64) ** 2)).sum(axis=0)
            n_heavy = int(np.sum(np.asarray(Z) > 1))
            r_c = 0.5 * (bin_edges[:-1] + bin_edges[1:])
            return dict(Q=np.asarray(Q, dtype=np.float64), I=I, I_n=I / max(n_heavy, 1), hist=hist.astype(np.float64),
                        r_c=np.asarray(r_c, dtype=np.float64), unique_Z=unique_Z, n_heavy=n_heavy, backend="opencl")
        except Exception as e:
            print(f"debye_I: GPU path failed ({e}); falling back to numpy")
    out = debye_I_numpy(pos, Z, Q, r_max=r_max, dr=dr)
    out["backend"] = "numpy"
    return out


def fwhm_near(Q: np.ndarray, I: np.ndarray, q0: float, window: float = 0.8) -> dict:
    m = (Q > q0 - window) & (Q < q0 + window)
    if int(m.sum()) < 5:
        return dict(q_peak=float("nan"), I_peak=float("nan"), fwhm=float("nan"))
    q, y = Q[m], I[m]
    k = int(np.argmax(y))
    ypk, qpk = float(y[k]), float(q[k])
    half = 0.5 * ypk
    lo = k
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = k
    while hi < len(y) - 1 and y[hi] > half:
        hi += 1
    return dict(q_peak=qpk, I_peak=ypk, fwhm=float(q[min(hi, len(q) - 1)] - q[max(lo, 0)]))


def _split_bonds(bonds_ij, Z):
    """Return (heavy–heavy, X–H) bond index arrays."""
    bij = np.asarray(bonds_ij, dtype=np.int32).reshape(-1, 2)
    Z = np.asarray(Z, dtype=np.int32)
    zi, zj = Z[bij[:, 0]], Z[bij[:, 1]]
    hh = bij[(zi > 1) & (zj > 1)]
    xh = bij[((zi > 1) & (zj == 1)) | ((zi == 1) & (zj > 1))]
    return hh, xh


def _equal_limits(pos, pad=1.05):
    c = pos.mean(axis=0)
    r = float(np.max(np.linalg.norm(pos - c, axis=1))) * pad
    if r < 1e-6:
        r = 1.0
    return c, r


def _draw_structure_2d(ax, pos, Z, delta, hh, xh, norm, cmap, i0=0, i1=1, labels=("x", "y")):
    """Orthographic projection on axes (i0,i1): strained X–X, thin X–H, H dots."""
    from matplotlib.collections import LineCollection
    segs, cols = [], []
    for (ia, ja), d in zip(hh, delta):
        segs.append([pos[ia, [i0, i1]], pos[ja, [i0, i1]]])
        cols.append(cmap(norm(d)))
    if segs:
        ax.add_collection(LineCollection(segs, colors=cols, linewidths=1.8, alpha=0.95, zorder=3))
    if xh.shape[0]:
        segs_h = [[pos[ia, [i0, i1]], pos[ja, [i0, i1]]] for ia, ja in xh]
        ax.add_collection(LineCollection(segs_h, colors="#7ec8e3", linewidths=0.55, alpha=0.55, zorder=2))
    ph = pos[Z > 1]
    pH = pos[Z == 1]
    ax.scatter(ph[:, i0], ph[:, i1], c="#333333", s=14, zorder=4, linewidths=0)
    if pH.shape[0]:
        ax.scatter(pH[:, i0], pH[:, i1], c="#cde8ff", s=9, edgecolors="#4a90b8", linewidths=0.3, zorder=5)
    c, r = _equal_limits(pos)
    ax.set_xlim(c[i0] - r, c[i0] + r)
    ax.set_ylim(c[i1] - r, c[i1] + r)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(f"{labels[0]} (Å)")
    ax.set_ylabel(f"{labels[1]} (Å)")
    ax.grid(True, alpha=0.2)


def _draw_structure_3d(ax, pos, Z, delta, hh, xh, norm, cmap):
    """3D view with commensurate axes + H passivation shown."""
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    segs = [[pos[ia], pos[ja]] for ia, ja in hh]
    cols = [cmap(norm(d)) for d in delta]
    if segs:
        ax.add_collection3d(Line3DCollection(segs, colors=cols, linewidths=1.5, alpha=0.95))
    if xh.shape[0]:
        segs_h = [[pos[ia], pos[ja]] for ia, ja in xh]
        ax.add_collection3d(Line3DCollection(segs_h, colors="#7ec8e3", linewidths=0.45, alpha=0.45))
    ph = pos[Z > 1]
    pH = pos[Z == 1]
    ax.scatter(ph[:, 0], ph[:, 1], ph[:, 2], c="#444444", s=8, depthshade=False, alpha=0.7)
    if pH.shape[0]:
        ax.scatter(pH[:, 0], pH[:, 1], pH[:, 2], c="#cde8ff", s=5, depthshade=False, alpha=0.85)
    c, r = _equal_limits(pos)
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    try:
        ax.set_box_aspect((1.0, 1.0, 1.0))
    except Exception:
        pass
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_zlabel("z (Å)")
    ax.view_init(elev=22, azim=38)


def plot_strain_pdf_xrd(pos, Z, bonds_ij, out_png, title="", Q=None, prefer_gpu=True):
    """2×2 figure: XY ortho (+H) | PDF ; 3D equal-aspect (+H) | powder XRD."""
    import matplotlib.pyplot as plt
    from matplotlib import cm
    from matplotlib.colors import Normalize

    pos = np.asarray(pos, dtype=np.float64)
    Z = np.asarray(Z, dtype=np.int32)
    st = bond_strain(pos, bonds_ij, Z)
    hh, xh = _split_bonds(bonds_ij, Z)
    # align strain deltas with hh order from bond_strain (same heavy_bonds filter)
    if hh.shape[0] != st["bonds_ij"].shape[0]:
        raise RuntimeError(f"plot: hh/strain bond count mismatch {hh.shape[0]} vs {st['bonds_ij'].shape[0]}")
    Zx = st["Z_heavy"]
    el = {14: "Si", 6: "C"}.get(Zx, f"Z{Zx}")
    nH = int(np.sum(Z == 1))
    pdf = pair_histogram_XX(pos, Z, Zx, dr=0.02)
    if Q is None:
        Q = np.linspace(0.8, 7.0, 521)
    xrd = debye_I(pos, Z, Q, r_max=pdf["r_max"], dr=0.02, prefer_gpu=prefer_gpu)
    pk = fwhm_near(xrd["Q"], xrd["I_n"], BULK_Q["111"])

    vmax = max(0.02, float(np.percentile(np.abs(st["delta"]), 98)))
    norm = Normalize(vmin=-vmax, vmax=vmax)
    cmap = cm.coolwarm

    fig = plt.figure(figsize=(12.5, 10.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.0], wspace=0.28, hspace=0.30)
    ax_xy = fig.add_subplot(gs[0, 0])
    ax_pdf = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0], projection="3d")
    ax_xrd = fig.add_subplot(gs[1, 1])

    _draw_structure_2d(ax_xy, pos, Z, st["delta"], st["bonds_ij"], xh, norm, cmap, 0, 1, ("x", "y"))
    ax_xy.set_title(f"XY ortho  (+{nH} H)  ⟨δ⟩={st['delta_mean']*100:.2f}%  σ={st['delta_std']*100:.2f}%")

    _draw_structure_3d(ax3, pos, Z, st["delta"], st["bonds_ij"], xh, norm, cmap)
    ax3.set_title(f"3D equal aspect  ℓ₀={st['l0']:.4f} Å  X–H cyan")

    mappable = cm.ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array(st["delta"])
    cb = fig.colorbar(mappable, ax=[ax_xy, ax3], shrink=0.55, pad=0.04, fraction=0.046)
    cb.set_label("δ = (ℓ−ℓ₀)/ℓ₀  (X–X bonds)")

    ax_pdf.fill_between(pdf["r_c"], pdf["hist"], step="mid", color="C0", alpha=0.35)
    ax_pdf.plot(pdf["r_c"], pdf["hist"], color="C0", lw=1.0, drawstyle="steps-mid")
    for k in range(1, 6):
        ax_pdf.axvline(k * st["l0"], color="0.7", lw=0.7, ls=":")
    ax_pdf.set_xlim(0.0, min(20.0, pdf["r_max"]))
    ax_pdf.set_xlabel("r (Å)")
    ax_pdf.set_ylabel("pair count H(r)")
    ax_pdf.set_title(f"PDF  {el}–{el}  (N_X={pdf['n_X']})")
    ax_pdf.grid(True, alpha=0.25)

    ax_xrd.plot(xrd["Q"], xrd["I_n"], color="C3", lw=1.3)
    ymax = float(np.nanmax(xrd["I_n"])) * 1.05
    if not (ymax > 0):
        ymax = 1.0
    ax_xrd.set_ylim(0.0, ymax)
    for hkl, q0 in BULK_Q.items():
        ax_xrd.axvline(q0, color="0.65", lw=0.7, ls=":")
        ax_xrd.text(q0 + 0.03, ymax * 0.92, hkl, fontsize=7, color="0.4", rotation=90, va="top")
    ax_xrd.set_xlim(0.8, 6.5)
    ax_xrd.set_xlabel("Q (Å⁻¹)")
    ax_xrd.set_ylabel("I(Q) / N_heavy")
    fwhm = pk["fwhm"]
    Dsch = (2.0 * np.pi * 0.9 / fwhm) if (fwhm == fwhm and fwhm > 0) else float("nan")
    ax_xrd.set_title(f"powder Debye ({xrd['backend']})  (111) FWHM={fwhm:.3f} Å⁻¹  D≈{Dsch:.1f} Å")
    ax_xrd.grid(True, alpha=0.25)

    fig.suptitle(title, fontsize=12, y=0.995)
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    plt.close(fig)
    return dict(strain=st, pdf=pdf, xrd=xrd, peak_111=pk, D_scherrer_A=Dsch, n_H=nH)


# Passivation-series overlay colors. Keys are the chemistry suffix after shape_.
_OVERLAY_PASSIV = (
    ("H", "#1b9e77"), ("H_fuse", "#d95f02"),
    ("silyl1", "#7570b3"), ("silyl1_fuse", "#e7298a"),
    ("silyl2", "#66a61e"), ("silyl2_fuse", "#e6ab02"),
    ("silyl111", "#a6761d"), ("silyl111_fuse", "#666666"),
)
_OVERLAY_PASSIV_COLOR = dict(_OVERLAY_PASSIV)
_OVERLAY_SHAPE_PREFIX = (
    ("truncated_octahedron_", "trunc"),
    ("octahedron_", "octa"),
    ("cube_", "cube"),
)


def overlay_line_style(label: str, lw: float = 0.5, force_solid: bool = False) -> dict:
    """Map crystal id → color / linestyle / short legend.

    Combined overlay: cube solid, truncated_octahedron dashed, octahedron dotted (same passivation color).
    Split overlays: force_solid=True → all solid, legend is passivation only.
    """
    lab = str(label)
    rest, prefix, ls = None, None, "-"
    for pfx, short in _OVERLAY_SHAPE_PREFIX:
        if lab.startswith(pfx):
            rest, prefix = lab[len(pfx):], short
            if short == "trunc":
                ls = "-" if force_solid else "--"
            elif short == "octa":
                ls = "-" if force_solid else ":"
            else:
                ls = "-"
            break
    if rest is None:
        raise ValueError(f"overlay_line_style: expected cube_*/octahedron_*/truncated_octahedron_*, got {lab!r}")
    if rest not in _OVERLAY_PASSIV_COLOR:
        raise KeyError(f"overlay_line_style: unknown passivation {rest!r} in {lab!r}; known {list(_OVERLAY_PASSIV_COLOR)}")
    short_lab = rest.replace("_", " ") if force_solid else f"{prefix} {rest.replace('_', ' ')}"
    return dict(color=_OVERLAY_PASSIV_COLOR[rest], ls=ls, lw=float(lw), short=short_lab, passiv=rest, prefix=prefix)


def _compute_overlay_curves(series, Q=None, r_max=None, dr=0.02, prefer_gpu=True, Zx=14):
    if not series:
        raise ValueError("plot_pdf_xrd_overlay: empty series")
    if Q is None:
        Q = np.linspace(0.8, 7.0, 521)
    Q = np.asarray(Q, dtype=np.float64)
    rmax_used = float(r_max) if r_max is not None else max(
        float(np.linalg.norm(np.asarray(s["pos"], dtype=np.float64).max(0) - np.asarray(s["pos"], dtype=np.float64).min(0))) + 2.0
        for s in series)
    l0 = float(BULK_NN[int(Zx)])
    curves = []
    for s in series:
        lab = s["label"]
        pos = np.asarray(s["pos"], dtype=np.float64)
        Z = np.asarray(s["Z"], dtype=np.int32)
        pdf = pair_histogram_XX(pos, Z, int(Zx), r_max=rmax_used, dr=dr)
        xrd = debye_I(pos, Z, Q, r_max=rmax_used, dr=dr, prefer_gpu=prefer_gpu)
        curves.append(dict(label=lab, pdf=pdf, xrd=xrd))
    return dict(curves=curves, r_max=rmax_used, Q=Q, l0=l0)


def _draw_pdf_xrd_overlay(curves, out_png, title, l0, r_max, lw=0.5, force_solid=False):
    """2×2 PDF | XRD ; first-shell zoom | (111) zoom. Thin lines so overlaps stay readable."""
    import matplotlib.pyplot as plt
    if not curves:
        raise ValueError("_draw_pdf_xrd_overlay: empty curves")
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2))
    ax_pdf, ax_xrd = axes[0, 0], axes[0, 1]
    ax_pdfz, ax_xrdz = axes[1, 0], axes[1, 1]
    for c in curves:
        sty = overlay_line_style(c["label"], lw=lw, force_solid=force_solid)
        kw = dict(color=sty["color"], ls=sty["ls"], lw=sty["lw"], label=sty["short"])
        ax_pdf.plot(c["pdf"]["r_c"], c["pdf"]["g"], **kw)
        ax_xrd.plot(c["xrd"]["Q"], c["xrd"]["I_n"], **kw)
        ax_pdfz.plot(c["pdf"]["r_c"], c["pdf"]["g"], **kw)
        ax_xrdz.plot(c["xrd"]["Q"], c["xrd"]["I_n"], **kw)
    for k in range(1, 6):
        ax_pdf.axvline(k * l0, color="0.75", lw=0.6, ls=":")
        ax_pdfz.axvline(k * l0, color="0.75", lw=0.6, ls=":")
    ax_pdf.set_xlim(0.0, min(20.0, r_max))
    ax_pdf.set_xlabel("r (Å)"); ax_pdf.set_ylabel("g(r)")
    ax_pdf.set_title("PDF  Si–Si  g(r) = H(r)/(4πr² dr N_Si)")
    ax_pdf.grid(True, alpha=0.25)
    ax_pdf.legend(fontsize=7, ncol=2, loc="upper right", framealpha=0.9)
    ax_pdfz.set_xlim(2.0, 5.0)
    ax_pdfz.set_xlabel("r (Å)"); ax_pdfz.set_ylabel("g(r)")
    ax_pdfz.set_title("PDF zoom — 1st / 2nd shell (ℓ₀ dotted)")
    ax_pdfz.grid(True, alpha=0.25)
    ymax = max(float(np.nanmax(c["xrd"]["I_n"])) for c in curves) * 1.05
    if not (ymax > 0):
        ymax = 1.0
    for ax in (ax_xrd, ax_xrdz):
        for q0 in BULK_Q.values():
            ax.axvline(q0, color="0.65", lw=0.6, ls=":")
        ax.set_ylim(0.0, ymax)
        ax.grid(True, alpha=0.25)
        ax.set_ylabel("I(Q) / N_heavy")
    for hkl, q0 in BULK_Q.items():
        ax_xrd.text(q0 + 0.03, ymax * 0.92, hkl, fontsize=7, color="0.4", rotation=90, va="top")
    ax_xrd.set_xlim(0.8, 6.5)
    ax_xrd.set_xlabel("Q (Å⁻¹)")
    ax_xrd.set_title("powder Debye")
    ax_xrdz.set_xlim(BULK_Q["111"] - 0.55, BULK_Q["111"] + 0.55)
    ax_xrdz.set_xlabel("Q (Å⁻¹)")
    ax_xrdz.set_title("(111) zoom")
    ax_xrdz.legend(fontsize=7, ncol=2, loc="upper right", framealpha=0.9)
    fig.suptitle(title, fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_pdf_xrd_overlay(series, out_png, Q=None, r_max=None, dr=0.02, prefer_gpu=True, title="", Zx=14, lw=0.5, force_solid=False):
    """Overlay Si–Si g(r) and powder I(Q)/N_heavy for many crystals on shared axes.

    series: list of dict(label, pos, Z). PDF uses g(r)=H(r)/(4πr² dr N_X) so different N do not dominate.
    2×2: PDF | XRD ; first-shell zoom | (111) zoom. Default lw=0.5. Combined: cube solid, trunc dashed.
    """
    pack = _compute_overlay_curves(series, Q=Q, r_max=r_max, dr=dr, prefer_gpu=prefer_gpu, Zx=Zx)
    _draw_pdf_xrd_overlay(pack["curves"], out_png, title or "overlay PDF + powder XRD  (cube solid, trunc dashed)",
                          pack["l0"], pack["r_max"], lw=lw, force_solid=force_solid)
    return pack


def plot_pdf_xrd_overlay_split(series, out_all, out_cube, out_trunc, Q=None, r_max=None, dr=0.02, prefer_gpu=True, Zx=14, lw=0.5):
    """One combined overlay (cube solid / trunc dashed) plus color-only cube and trunc splits."""
    pack = _compute_overlay_curves(series, Q=Q, r_max=r_max, dr=dr, prefer_gpu=prefer_gpu, Zx=Zx)
    cube = [c for c in pack["curves"] if str(c["label"]).startswith("cube_")]
    trunc = [c for c in pack["curves"] if str(c["label"]).startswith("truncated_octahedron_")]
    if not cube:
        raise ValueError("plot_pdf_xrd_overlay_split: no cube_* curves")
    if not trunc:
        raise ValueError("plot_pdf_xrd_overlay_split: no truncated_octahedron_* curves")
    _draw_pdf_xrd_overlay(pack["curves"], out_all, "all 12 — cube solid, trunc dashed  (lw=0.5)", pack["l0"], pack["r_max"], lw=lw, force_solid=False)
    _draw_pdf_xrd_overlay(cube, out_cube, "cube {100} only — color = passivation  (lw=0.5)", pack["l0"], pack["r_max"], lw=lw, force_solid=True)
    _draw_pdf_xrd_overlay(trunc, out_trunc, "truncated octahedron {111}+{100} only — color = passivation  (lw=0.5)", pack["l0"], pack["r_max"], lw=lw, force_solid=True)
    return pack
