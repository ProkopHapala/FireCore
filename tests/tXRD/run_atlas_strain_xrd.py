#!/usr/bin/env python3
"""Relax chem-atlas L2/L3 crystals with surface nonbond, then PDF + powder XRD + strain map.

Uses the atlas collision-group policy (--nonbond surface): LJ only on H + undercoordinated
heavies, Exclusion2 (skip 1–2/1–3), bulk 4-coordinated X has REQs=0. See
doc/Topics/FTIR_Nanocrystals/ChemAtlas_MMFF_relax.md and doc/topical_audit/XRD.md.

Run from repo root (MMFF needs tests/tMMFF/data):
    python3 tests/tXRD/run_atlas_strain_xrd.py
    python3 tests/tXRD/run_atlas_strain_xrd.py --tier L2 --elem Si
    python3 tests/tXRD/run_atlas_strain_xrd.py --shapes cube octahedron --skip-relax
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

ATLAS = REPO / "tests/tSiNCs/OUT_chem_atlas/atlas"
OUT = REPO / "tests/tSiNCs/OUT_XRD/atlas_strain"
SHAPES_L1 = ("cube", "cube_5ring", "cube_7ring", "octahedron", "octahedron_5ring", "octahedron_7ring")
SHAPES_L2 = ("cube", "octahedron", "truncated_octahedron", "rhombic_dodecahedron")
SHAPES_L3 = SHAPES_L2
TIER_DIR = {"L1": "L1_dft", "L2": "L2_dftb", "L3": "L3_ff"}
SHAPES_BY_TIER = {"L1": SHAPES_L1, "L2": SHAPES_L2, "L3": SHAPES_L3}


def resolve_mol2(tier: str, shape: str, elem: str, prefer_relaxed: bool = True) -> Path:
    """Prefer atlas surface-NB relaxed.mol2 (L1); else init.mol2 / flat names."""
    tier_name = TIER_DIR[tier]
    nested = ATLAS / tier_name / shape / elem
    candidates = []
    if prefer_relaxed:
        candidates += [nested / "relaxed.mol2", ATLAS / tier_name / f"{shape}_{elem}_relaxed.mol2"]
    candidates += [nested / "init.mol2", ATLAS / tier_name / f"{shape}_{elem}.mol2"]
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError(f"no mol2 for {tier}/{shape}/{elem}; tried {[str(c) for c in candidates]}")


def load_mol2_pack(mol2: Path):
    from pyBall.atomicUtils import loadMol2
    apos, atypes, enames, qs, bonds, *rest = loadMol2(str(mol2))
    pos = np.asarray(apos, dtype=np.float64)
    Z = np.asarray(atypes, dtype=np.int32).reshape(-1)
    if Z.shape[0] != pos.shape[0]:
        # some loaders return enames only — derive Z
        from pyBall import elements
        en = np.asarray(enames).reshape(-1)
        Z = np.array([int(elements.ELEMENT_DICT[str(e)][0]) for e in en], dtype=np.int32)
    bij = []
    for b in bonds or []:
        if b is None:
            continue
        if isinstance(b, (list, tuple, np.ndarray)) and len(b) >= 2:
            ia, ja = int(b[0]), int(b[1])
        else:
            continue
        if ia == ja:
            continue
        bij.append((min(ia, ja), max(ia, ja)))
    if not bij:
        raise ValueError(f"{mol2}: no bonds in mol2")
    bonds_ij = np.array(sorted(set(bij)), dtype=np.int32)
    return pos, Z, bonds_ij


def relax_surface(mol2: Path, out_dir: Path, nstep_max: int, fconv: float) -> dict:
    from pyBall.nanocrystal_pipeline import relax
    out_dir.mkdir(parents=True, exist_ok=True)
    pos0, Z, bonds_ij = load_mol2_pack(mol2)
    out_npz = out_dir / "02_relaxed.npz"
    out_xyz = out_dir / "relaxed.xyz"
    status_path = out_dir / "02_relaxed.status.json"
    print(f"  relax --nonbond surface  N={pos0.shape[0]}  nstep={nstep_max}  fconv={fconv}")
    t0 = time.perf_counter()
    st = relax(
        mol2, out_npz, out_xyz=out_xyz, nstep_max=nstep_max, fconv=fconv,
        allow_unconverged=False, bonds_ij=bonds_ij, Z_init=Z, nonbond="surface",
    )
    dt = time.perf_counter() - t0
    data = np.load(out_npz)
    pos = np.asarray(data["pos"], dtype=np.float64)
    Z2 = np.asarray(data["Z"], dtype=np.int32)
    bij = np.asarray(data["bonds_ij"], dtype=np.int32) if "bonds_ij" in data.files else bonds_ij
    rg0 = float(np.sqrt(np.mean(np.sum((pos0 - pos0.mean(0)) ** 2, axis=1))))
    rg = float(np.sqrt(np.mean(np.sum((pos - pos.mean(0)) ** 2, axis=1))))
    if rg < 0.5 * rg0:
        raise RuntimeError(f"relax collapsed particle: Rg {rg0:.3f} → {rg:.3f} Å")
    st = dict(st)
    st.update(dt_s=dt, Rg_init=rg0, Rg=rg, n_bonds=int(bij.shape[0]))
    status_path.write_text(json.dumps(st, indent=2))
    print(f"  done: fmax={st['fmax']:.3e}  steps={st['n_steps']}  n_surf={st['n_surf']} n_bulk={st['n_bulk']}  "
          f"Rg {rg0:.2f}→{rg:.2f} Å  ({dt:.1f}s)")
    return dict(pos=pos, Z=Z2, bonds_ij=bij, status=st, pos0=pos0)


def load_relaxed(out_dir: Path, mol2: Path) -> dict:
    npz = out_dir / "02_relaxed.npz"
    if not npz.is_file():
        raise FileNotFoundError(npz)
    data = np.load(npz)
    pos = np.asarray(data["pos"], dtype=np.float64)
    Z = np.asarray(data["Z"], dtype=np.int32)
    if "bonds_ij" in data.files and np.asarray(data["bonds_ij"]).size:
        bij = np.asarray(data["bonds_ij"], dtype=np.int32).reshape(-1, 2)
    else:
        _, _, bij = load_mol2_pack(mol2)
    pos0, _, _ = load_mol2_pack(mol2)
    st = json.loads((out_dir / "02_relaxed.status.json").read_text()) if (out_dir / "02_relaxed.status.json").is_file() else {}
    return dict(pos=pos, Z=Z, bonds_ij=bij, status=st, pos0=pos0)


def process_one(tier: str, shape: str, elem: str, skip_relax: bool, nstep_max: int, fconv: float, prefer_gpu: bool):
    from pyBall.XRD.strain_pdf import plot_strain_pdf_xrd
    mol2 = resolve_mol2(tier, shape, elem, prefer_relaxed=True)
    out_dir = OUT / tier / f"{shape}_{elem}"
    out_dir.mkdir(parents=True, exist_ok=True)
    atlas_already_relaxed = mol2.name.startswith("relaxed") or mol2.name.endswith("_relaxed.mol2")
    print(f"\n=== {tier}/{shape}_{elem}  ← {mol2} ===")
    if skip_relax and (out_dir / "02_relaxed.npz").is_file():
        pack = load_relaxed(out_dir, mol2)
        print(f"  reuse OUT relaxed: fmax={pack['status'].get('fmax')}  N={pack['pos'].shape[0]}")
        src = "OUT cache"
    elif atlas_already_relaxed and (skip_relax or tier == "L1"):
        # L1 atlas was already FIRE-relaxed with surface NB — use it (skip re-relax by default)
        pos, Z, bij = load_mol2_pack(mol2)
        rg = float(np.sqrt(np.mean(np.sum((pos - pos.mean(0)) ** 2, axis=1))))
        st = dict(status="atlas_relaxed", natoms=int(pos.shape[0]), fmax=None, n_steps=None,
                  n_surf=None, n_bulk=None, Rg=rg, nonbond="surface(atlas)")
        np.savez(out_dir / "02_relaxed.npz", pos=pos, Z=Z, bonds_ij=bij, natoms=pos.shape[0])
        (out_dir / "02_relaxed.status.json").write_text(json.dumps(st, indent=2))
        pack = dict(pos=pos, Z=Z, bonds_ij=bij, status=st, pos0=pos)
        print(f"  use atlas relaxed: N={pos.shape[0]}  Rg={rg:.2f} Å")
        src = "atlas relaxed"
    else:
        # L2/L3: start from init (or re-relax if asked)
        mol_init = resolve_mol2(tier, shape, elem, prefer_relaxed=False)
        pack = relax_surface(mol_init, out_dir, nstep_max=nstep_max, fconv=fconv)
        src = "FIRE surface NB"

    title = f"{tier} {shape} {elem}  ({src})"
    png = out_dir / "strain_pdf_xrd.png"
    res = plot_strain_pdf_xrd(pack["pos"], pack["Z"], pack["bonds_ij"], png, title=title, prefer_gpu=prefer_gpu)
    # also save numerical payload
    st = res["strain"]
    pdf = res["pdf"]
    xrd = res["xrd"]
    np.savez(
        out_dir / "strain_pdf_xrd.npz",
        pos=pack["pos"], Z=pack["Z"], bonds_ij=pack["bonds_ij"],
        ell=st["ell"], delta=st["delta"], r_mid=st["r_mid"], l0=st["l0"],
        pdf_r=pdf["r_c"], pdf_H=pdf["hist"], pdf_g=pdf["g"],
        Q=xrd["Q"], I=xrd["I"], I_n=xrd["I_n"],
        peak_111_q=res["peak_111"]["q_peak"], peak_111_fwhm=res["peak_111"]["fwhm"],
        D_scherrer_A=res["D_scherrer_A"],
    )
    # radial strain profile
    try:
        import matplotlib.pyplot as plt
        order = np.argsort(st["r_mid"])
        fig, ax = plt.subplots(figsize=(6.0, 3.6))
        ax.scatter(st["r_mid"], st["delta"] * 100.0, s=8, c=st["delta"], cmap="coolwarm", alpha=0.7)
        # binned mean
        nb = 12
        edges = np.linspace(0.0, st["r_mid"].max() + 1e-6, nb + 1)
        which = np.digitize(st["r_mid"], edges) - 1
        rm, dm = [], []
        for i in range(nb):
            m = which == i
            if m.sum() < 3:
                continue
            rm.append(0.5 * (edges[i] + edges[i + 1]))
            dm.append(100.0 * st["delta"][m].mean())
        if rm:
            ax.plot(rm, dm, "k-", lw=1.5, label="shell mean")
        ax.axhline(0.0, color="0.5", lw=0.8)
        ax.set_xlabel("bond midpoint radius (Å)")
        ax.set_ylabel("δ (%)")
        ax.set_title(f"{title} — radial strain")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.25)
        fig.tight_layout()
        fig.savefig(out_dir / "strain_radial.png", dpi=130)
        plt.close(fig)
    except Exception as e:
        print(f"  radial plot skipped: {e}")

    summary = dict(
        id=f"{tier}/{shape}_{elem}",
        N=int(pack["pos"].shape[0]),
        n_heavy=int(np.sum(pack["Z"] > 1)),
        n_H=int(np.sum(pack["Z"] == 1)),
        fmax=pack["status"].get("fmax"),
        n_steps=pack["status"].get("n_steps"),
        n_surf=pack["status"].get("n_surf"),
        n_bulk=pack["status"].get("n_bulk"),
        Rg=pack["status"].get("Rg"),
        source=src,
        l0=st["l0"],
        delta_mean_pct=100.0 * st["delta_mean"],
        delta_std_pct=100.0 * st["delta_std"],
        delta_min_pct=100.0 * st["delta_min"],
        delta_max_pct=100.0 * st["delta_max"],
        Q_111=res["peak_111"]["q_peak"],
        FWHM_111=res["peak_111"]["fwhm"],
        D_scherrer_A=res["D_scherrer_A"],
        png=str(png),
    )
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"  ⟨δ⟩={summary['delta_mean_pct']:.3f}%  σδ={summary['delta_std_pct']:.3f}%  "
          f"(111) FWHM={summary['FWHM_111']:.3f}  D≈{summary['D_scherrer_A']:.1f} Å")
    print(f"  wrote {png}")
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", choices=("L1", "L2", "L3", "L1L2", "both"), default="L1L2",
                    help="L1 includes cube/octa ±5/7-ring; L1L2 = L1 defects + L2 defectless")
    ap.add_argument("--elem", choices=("Si", "C", "both"), default="Si")
    ap.add_argument("--shapes", nargs="+", default=None, help="subset of shapes")
    ap.add_argument("--skip-relax", action="store_true", help="reuse OUT/*/02_relaxed.npz when present")
    ap.add_argument("--nstep-max", type=int, default=8000)
    ap.add_argument("--fconv", type=float, default=1e-3, help="FIRE force convergence (atlas L1 used 0.01)")
    ap.add_argument("--no-gpu", action="store_true")
    args = ap.parse_args()

    if args.tier == "both":
        tiers = ("L2", "L3")
    elif args.tier == "L1L2":
        tiers = ("L1", "L2")
    else:
        tiers = (args.tier,)
    elems = ("Si", "C") if args.elem == "both" else (args.elem,)
    rows = []
    for tier in tiers:
        shapes = tuple(args.shapes) if args.shapes else SHAPES_BY_TIER[tier]
        for shape in shapes:
            for elem in elems:
                rows.append(process_one(tier, shape, elem, skip_relax=args.skip_relax,
                                        nstep_max=args.nstep_max, fconv=args.fconv, prefer_gpu=not args.no_gpu))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(rows, indent=2))
    lines = ["# Atlas strain + PDF + powder XRD\n",
             "Surface-nonbond MMFF · L1 uses atlas relaxed (+5/7-ring) · L2 FIRE from init.\n",
             "| id | N | nH | ⟨δ⟩ % | σδ % | (111) FWHM | D_Scherrer / Å | plot |\n|---|---:|---:|---:|---:|---:|---:|---|\n"]
    for r in rows:
        rel = Path(r["png"]).relative_to(OUT)
        lines.append(f"| `{r['id']}` | {r['N']} | {r.get('n_H','')} | {r['delta_mean_pct']:.3f} | {r['delta_std_pct']:.3f} | "
                     f"{r['FWHM_111']:.3f} | {r['D_scherrer_A']:.1f} | [{rel}]({rel}) |\n")
    (OUT / "index.md").write_text("".join(lines))
    write_overview_html(rows)
    print(f"\nWrote {OUT/'summary.json'}, {OUT/'index.md'}, {OUT/'index.html'}")


def write_overview_html(rows: list[dict]):
    """Dark overview page (same style as OUT_FFfit_plots/*/index.html)."""
    def rel(p):
        return str(Path(p).resolve().relative_to(OUT.resolve())) if p else ""

    def aid(r):
        return r["id"].replace("/", "_")

    def row_tr(r):
        fmax = r.get("fmax")
        fmax_s = f"{fmax:.2e}" if isinstance(fmax, (int, float)) and fmax == fmax else "—"
        rg = r.get("Rg")
        rg_s = f"{rg:.2f}" if isinstance(rg, (int, float)) and rg == rg else "—"
        return (
            f"<tr><td><a href=\"#{aid(r)}\"><code>{r['id']}</code></a></td>"
            f"<td class=\"num\">{r['N']}</td><td class=\"num\">{r['n_heavy']}</td>"
            f"<td class=\"num\">{r.get('n_H','—')}</td>"
            f"<td class=\"num\">{fmax_s}</td><td class=\"num\">{rg_s}</td>"
            f"<td class=\"num\">{r['delta_mean_pct']:.3f}</td><td class=\"num\">{r['delta_std_pct']:.3f}</td>"
            f"<td class=\"num\">{r['delta_min_pct']:.2f} … {r['delta_max_pct']:.2f}</td>"
            f"<td class=\"num\">{r['FWHM_111']:.3f}</td><td class=\"num\">{r['D_scherrer_A']:.1f}</td>"
            f"<td>{r.get('source','')}</td></tr>\n"
        )

    sections = []
    for r in rows:
        png = rel(r["png"])
        radial = str(Path(png).with_name("strain_radial.png"))
        sections.append(
            f"<h2 id=\"{aid(r)}\">{r['id']}</h2>\n"
            f"<div class=\"grid2\">\n"
            f"  <div class=\"card\"><img src=\"{png}\" alt=\"{r['id']} strain PDF XRD\">"
            f"<div class=\"cap\">2×2 — XY+H / PDF / 3D+H / XRD · ⟨δ⟩={r['delta_mean_pct']:.2f}% · D≈{r['D_scherrer_A']:.1f} Å</div></div>\n"
            f"  <div class=\"card\"><img src=\"{radial}\" alt=\"{r['id']} radial strain\">"
            f"<div class=\"cap\">radial δ(r<sub>mid</sub>)</div></div>\n"
            f"</div>\n"
        )

    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="UTF-8">
<title>Atlas strain · PDF · powder XRD</title>
<style>
body{{font-family:sans-serif;background:#1a1a2e;color:#e0e0e0;margin:0;padding:20px}}
h1{{color:#00d4ff;border-bottom:2px solid #00d4ff;padding-bottom:8px}}
h2{{color:#7ec8e3;margin-top:36px}}
.box{{background:#16213e;border:1px solid #0f3460;border-radius:8px;padding:16px;margin:12px 0}}
.warn{{color:#ff9800}}.muted{{color:#888}}
table{{border-collapse:collapse;width:100%;margin:12px 0}}
th{{background:#0f3460;color:#00d4ff;padding:8px 12px;text-align:left}}
td{{padding:6px 12px;border-bottom:1px solid #0f3460}}
td.num{{text-align:right;font-variant-numeric:tabular-nums}}
.grid2{{display:grid;grid-template-columns:2fr 1fr;gap:14px;align-items:start}}
@media (max-width:900px){{.grid2{{grid-template-columns:1fr}}}}
.card img{{width:100%;background:#111;border:1px solid #0f3460;border-radius:4px}}
.cap{{text-align:center;color:#888;font-size:0.9em;margin-top:4px}}
code{{color:#aad4f5}} a{{color:#7ec8e3}}
</style></head><body>
<h1>Atlas — bond strain · PDF · powder XRD</h1>
<p class="muted">Surface-nonbond MMFF · H shown (steric driver) · equal-aspect XY + 3D ·
ℓ₀(Si–Si)=2.3572 Å · <code>tests/tXRD/run_atlas_strain_xrd.py</code></p>
<div class="box">
<strong>Panels:</strong> XY ortho (+H) | PDF / 3D equal (+H) | XRD.
<strong>L1</strong> includes <code>*_5ring</code> / <code>*_7ring</code> (surface XH₂ collapse / insert — not bulk vacancy/interstitial).
<strong>L2</strong> defectless Wulff only (ring defects not generated at L2 yet).
</div>
<h2>Summary</h2>
<table>
<tr><th>id</th><th>N</th><th>N<sub>X</sub></th><th>nH</th><th>fmax</th><th>R<sub>g</sub></th>
<th>⟨δ⟩ %</th><th>σδ %</th><th>δ min…max %</th><th>(111) FWHM</th><th>D / Å</th><th>source</th></tr>
{"".join(row_tr(r) for r in rows)}
</table>
{"".join(sections)}
<p class="muted" style="margin-top:40px">Data: <a href="summary.json"><code>summary.json</code></a> ·
<a href="index.md"><code>index.md</code></a> · SSOT: <code>doc/topical_audit/XRD.md</code></p>
</body></html>
"""
    (OUT / "index.html").write_text(html)


if __name__ == "__main__":
    main()
