#!/usr/bin/env python3
"""Count hydrides and fail-loud if Wulff shapes are rods/slabs or mol2 still has a fake cell."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from pyBall.FFfit_utils import hydride_counts_from_coords

ZMAP = {'H': 1, 'C': 6, 'Si': 14}
HEAVY_COLOR = {6: '#404040', 14: '#daa520'}
# nLat=2 cube C–C 1.54 Å; Si–Si 2.35 Å. Cut between 1st and 2nd neighbor.
BOND_CUT = {6: 1.90, 14: 2.50}


def is_wulff_cs(parts):
    return len(parts) >= 2 and parts[-1] in ('C', 'Si')


def is_ring_defect(parts):
    if not is_wulff_cs(parts):
        return False
    return parts[-2].endswith('_5ring') or parts[-2].endswith('_7ring')


def load_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].strip())
    pos, Z = [], []
    for line in lines[2:2 + n]:
        w = line.split()
        Z.append(ZMAP[w[0]])
        pos.append([float(w[1]), float(w[2]), float(w[3])])
    return np.asarray(pos, float), np.asarray(Z, int)


# def size_tier(n):
#     if n < 100: return 'L1_dft'
#     if n < 1000: return 'L2_dftb'
#     return 'L3_ff'


def check_td_about_origin(rows, root):
    """Wulff crystals must have a heavy atom at 0 and Td images (C2, C3, S4, σd)."""
    nchk = 0
    for c in rows:
        parts = Path(c['id']).parts
        if not is_wulff_cs(parts) or is_ring_defect(parts):
            continue
        xyz = root / c['id'] / 'init.xyz'
        pos, Z = load_xyz(xyz)
        H = pos[Z != 1]
        if len(H) == 0:
            raise SystemExit(f'Td check: no heavies in {c["id"]}')
        r0 = np.linalg.norm(H, axis=1).min()
        if r0 > 0.12:
            raise SystemExit(f'Td check: no atom at origin in {c["id"]} (min|r|={r0:.4f} Å)')
        def pairing(P, Q, tol=0.12):
            d = np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=2)
            return float(d.min(axis=1).max())
        ops = {
            'C2z': H * [-1, -1, 1],
            'C2x': H * [1, -1, -1],
            'C2y': H * [-1, 1, -1],
            'C3': H[:, [1, 2, 0]],
            'S4z': np.stack([-H[:, 1], H[:, 0], -H[:, 2]], 1),
            'sigma_d': H[:, [1, 0, 2]],
        }
        for name, Q in ops.items():
            m = pairing(H, Q)
            if m > 0.12:
                raise SystemExit(f'Td check: {c["id"]} missing {name} (max mismatch {m:.4f} Å)')
        nchk += 1
    if nchk == 0:
        raise SystemExit('Td check: no Wulff C/Si entries')
    print(f'Td about origin OK ({nchk} crystals)')


def check_not_rod(rows, root):
    """Heavies must fill a roughly cubic AABB. A 1D row or slab is a generator bug."""
    nchk = 0
    for c in rows:
        parts = Path(c['id']).parts
        if not is_wulff_cs(parts):
            continue
        pos, Z = load_xyz(root / c['id'] / 'init.xyz')
        H = pos[Z != 1]
        span = H.max(0) - H.min(0)
        smin, smax = float(span.min()), float(span.max())
        if smin < 4.0:
            raise SystemExit(f'3D check: {c["id"]} heavy span {span} Å is a molecule/rod (min {smin:.3f} < 4 Å)')
        ani = smax / smin
        if ani > 1.25:
            raise SystemExit(f'3D check: {c["id"]} heavy bbox anisotropy {ani:.3f} spans {span} Å — not a cube/octa/dodeca')
        nchk += 1
    print(f'3D cubic AABB OK ({nchk} crystals)')


def check_mol2_no_lvs(root):
    """Wulff clusters are finite. @lvs is the replication supercell and makes MolecularBrowser draw PBC copies."""
    nchk = 0
    for mol2 in sorted(root.glob('**/init.mol2')):
        rel = mol2.parent.relative_to(root)
        if rel.parts and rel.parts[0] == 'L0_ref':
            continue
        text = mol2.read_text()
        if '@lvs' in text or '\nlvs ' in text:
            raise SystemExit(f'mol2 {rel}/init.mol2 still has lattice vectors — finite Wulff cluster must not')
        nchk += 1
    print(f'mol2 has no @lvs ({nchk} Wulff files)')


def _heavy_bonds(H, rcut):
    d = np.linalg.norm(H[:, None, :] - H[None, :, :], axis=2)
    ii, jj = np.where(np.triu(d < rcut, 1))
    return list(zip(ii, jj))


def _iso_xy(H):
    yaw, pitch = np.deg2rad(35.0), np.deg2rad(25.0)
    cy, sy = np.cos(yaw), np.sin(yaw)
    cp, sp = np.cos(pitch), np.sin(pitch)
    x, y, z = H[:, 0], H[:, 1], H[:, 2]
    vx = cy * x + sy * z
    vy = sp * sy * x + cp * y - sp * cy * z
    return vx, vy


def write_morphology_gallery(rows, root):
    """Heavies-only 001 + iso PNGs. Look at these before claiming a cube/octahedron."""
    shapes = ['cube', 'octahedron', 'truncated_octahedron', 'rhombic_dodecahedron']
    tiers = []
    for c in rows:
        parts = Path(c['id']).parts
        if len(parts) == 3 and parts[-1] == 'C' and parts[1] in shapes:
            if parts[0] not in tiers:
                tiers.append(parts[0])
    if not tiers:
        raise SystemExit('morphology gallery: no C Wulff entries')
    outdir = root / '_visual'
    outdir.mkdir(exist_ok=True)
    for view in ('001', 'iso'):
        fig, axs = plt.subplots(len(tiers), len(shapes), figsize=(3.2 * len(shapes), 3.2 * len(tiers)), squeeze=False)
        for it, tier in enumerate(tiers):
            for js, shape in enumerate(shapes):
                ax = axs[it][js]
                xyz = root / tier / shape / 'C' / 'init.xyz'
                if not xyz.exists():
                    ax.set_title(f'{tier}/{shape}\n(no distinct cut)', fontsize=8)
                    ax.set_xticks([]); ax.set_yticks([])
                    for spine in ax.spines.values():
                        spine.set_visible(False)
                    continue
                pos, Z = load_xyz(xyz)
                H = pos[Z != 1]
                Zh = int(Z[Z != 1][0])
                rcut = BOND_CUT[Zh]
                if view == '001':
                    u, v = H[:, 0], H[:, 1]
                else:
                    u, v = _iso_xy(H)
                for a, b in _heavy_bonds(H, rcut):
                    ax.plot([u[a], u[b]], [v[a], v[b]], color='#888', lw=0.4, zorder=1)
                ax.scatter(u, v, s=8, c=HEAVY_COLOR[Zh], edgecolors='none', zorder=2)
                ax.set_aspect('equal')
                ax.set_title(f'{tier}/{shape}\nN_heavy={len(H)}', fontsize=8)
                ax.set_xticks([]); ax.set_yticks([])
                for spine in ax.spines.values():
                    spine.set_visible(False)
        fig.suptitle(f'Heavies only, {view}  (C; Si is the same graph)', fontsize=11)
        fig.tight_layout()
        p = outdir / f'gallery_{view}.png'
        fig.savefig(p, dpi=140)
        plt.close(fig)
        print(f'wrote {p}')
    fig = plt.figure(figsize=(10, 5))
    for i, shape in enumerate(('cube', 'octahedron')):
        ax = fig.add_subplot(1, 2, i + 1, projection='3d')
        pos, Z = load_xyz(root / tiers[0] / shape / 'C' / 'init.xyz')
        H = pos[Z != 1]
        Zh = int(Z[Z != 1][0])
        rcut = BOND_CUT[Zh]
        for a, b in _heavy_bonds(H, rcut):
            ax.plot([H[a, 0], H[b, 0]], [H[a, 1], H[b, 1]], [H[a, 2], H[b, 2]], color='#888', lw=0.3)
        ax.scatter(H[:, 0], H[:, 1], H[:, 2], s=12, c=HEAVY_COLOR[Zh], depthshade=True)
        span = float((H.max(0) - H.min(0)).max())
        mid = 0.5 * (H.max(0) + H.min(0))
        ax.set_xlim(mid[0] - 0.55 * span, mid[0] + 0.55 * span)
        ax.set_ylim(mid[1] - 0.55 * span, mid[1] + 0.55 * span)
        ax.set_zlim(mid[2] - 0.55 * span, mid[2] + 0.55 * span)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=22, azim=35)
        ax.set_title(f'{tiers[0]}/{shape} 3D n_heavy={len(H)}')
        ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_zlabel('z')
    fig.tight_layout()
    p3 = outdir / 'gallery_3d_L1_cube_octa.png'
    fig.savefig(p3, dpi=140)
    plt.close(fig)
    print(f'wrote {p3}')


def _scatter_heavies(ax, xyz, view):
    pos, Z = load_xyz(xyz)
    H = pos[Z != 1]
    Zh = int(Z[Z != 1][0])
    rcut = BOND_CUT[Zh]
    u, v = (H[:, 0], H[:, 1]) if view == '001' else _iso_xy(H)
    for a, b in _heavy_bonds(H, rcut):
        ax.plot([u[a], u[b]], [v[a], v[b]], color='#888', lw=0.4, zorder=1)
    ax.scatter(u, v, s=8, c=HEAVY_COLOR[Zh], edgecolors='none', zorder=2)
    ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    return len(H)


def write_l1_ring_gallery(root):
    """L1 parent / 5-ring (remove XH2) / 7-ring (insert XH2) for cube and octa, C heavies."""
    cols = [('cube', 'parent'), ('cube_5ring', '5ring −XH₂'), ('cube_7ring', '7ring +XH₂'),
            ('octahedron', 'parent'), ('octahedron_5ring', '5ring −XH₂'), ('octahedron_7ring', '7ring +XH₂')]
    outdir = root / '_visual'
    outdir.mkdir(exist_ok=True)
    fig, axs = plt.subplots(1, len(cols), figsize=(3.0 * len(cols), 3.2), squeeze=False)
    for j, (folder, lab) in enumerate(cols):
        ax = axs[0][j]
        xyz = root / 'L1_dft' / folder / 'C' / 'init.xyz'
        if not xyz.exists():
            raise SystemExit(f'L1 ring gallery: missing {xyz}')
        nH = _scatter_heavies(ax, xyz, 'iso')
        ax.set_title(f'{lab}\n{folder} nH={nH}', fontsize=8)
    fig.suptitle('L1 ring defects (C heavies, iso). 5ring=collapse XH₂, 7ring=insert XH₂', fontsize=11)
    fig.tight_layout()
    p = outdir / 'gallery_L1_rings.png'
    fig.savefig(p, dpi=140)
    plt.close(fig)
    print(f'wrote {p}')


def check_rings(rows, root):
    nchk = 0
    for c in rows:
        parts = Path(c['id']).parts
        rj = root / c['id'] / 'rings.json'
        if not rj.exists():
            raise SystemExit(f'rings.json missing for {c["id"]}')
        d = json.loads(rj.read_text())
        hist = {int(k): int(v) for k, v in d['hist'].items()}
        if is_ring_defect(parts):
            name = parts[-2]
            if name.endswith('_5ring') and hist.get(5, 0) < 1:
                raise SystemExit(f'{c["id"]} 5ring has no 5-rings ({d["summary"]})')
            if name.endswith('_7ring') and hist.get(7, 0) < 1:
                raise SystemExit(f'{c["id"]} 7ring has no 7-rings ({d["summary"]})')
        nchk += 1
        print(f'  rings {c["id"]:40s}  {d["summary"]}')
    print(f'ring counts OK ({nchk} crystals)')


def check_relax(rows, root):
    """L0/L1 MMFF pre-relax: status json + no hard H···H clashes (<1.40 Å; geminal CH₂ is ~1.78)."""
    recs = []
    for c in rows:
        parts = Path(c['id']).parts
        if not parts or parts[0] not in ('L0_ref', 'L1_dft'):
            continue
        st = root / c['id'] / '02_relaxed.status.json'
        xyz = root / c['id'] / 'relaxed.xyz'
        if not st.exists() or not xyz.exists():
            raise SystemExit(f'relax missing for {c["id"]} (need 02_relaxed.status.json + relaxed.xyz)')
        d = json.loads(st.read_text())
        fmax = float(d['fmax'])
        print(f'  relax {c["id"]:40s}  fmax={fmax:.3e}  steps={d.get("n_steps")}  nonbond={d.get("nonbond")}  n_surf={d.get("n_surf")} n_bulk={d.get("n_bulk")}  conv={d.get("converged")}')
        if fmax > 1.0:
            raise SystemExit(f'relax exploded {c["id"]}: fmax={fmax:.3e}')
        pos, Z = load_xyz(xyz)
        hh = float('nan')
        H = pos[Z == 1]
        if len(H) >= 2:
            dmat = np.linalg.norm(H[:, None, :] - H[None, :, :], axis=2)
            np.fill_diagonal(dmat, np.inf)
            hh = float(dmat.min())
            if hh < 1.40:
                raise SystemExit(f'relax H···H clash {c["id"]}: min={hh:.3f} Å < 1.40')
        recs.append({**d, 'id': c['id'], 'hh_min': hh})
    if not recs:
        raise SystemExit('relax check: no L0/L1 crystals')
    print(f'relax OK ({len(recs)} L0/L1 crystals)')
    return recs


def check_si_c_parity(rows):
    """Same Wulff (tier/shape) must give identical N and swapped XH counts for C vs Si."""
    pairs = {}
    for c in rows:
        parts = Path(c['id']).parts
        if not is_wulff_cs(parts):
            continue
        key = str(Path(*parts[:-1]))
        pairs.setdefault(key, {})[parts[-1]] = c
    nchk = 0
    for key, d in sorted(pairs.items()):
        if 'C' not in d or 'Si' not in d:
            raise SystemExit(f'Si≢C: missing partner for {key} (have {sorted(d)})')
        c, s = d['C'], d['Si']
        if c['natoms'] != s['natoms']:
            raise SystemExit(f'Si≢C atom count {key}: C N={c["natoms"]} Si N={s["natoms"]}')
        if (c['CH'], c['CH2'], c['CH3']) != (s['SiH'], s['SiH2'], s['SiH3']):
            raise SystemExit(
                f'Si≢C hydrides {key}: C CH/CH2/CH3={c["CH"]}/{c["CH2"]}/{c["CH3"]} '
                f'Si SiH/SiH2/SiH3={s["SiH"]}/{s["SiH2"]}/{s["SiH3"]}'
            )
        nchk += 1
    if nchk == 0:
        raise SystemExit('Si≢C check: no C/Si Wulff pairs found (expected atlas/<tier>/<shape>/{C,Si}/)')
    print(f'Si ≡ C parity OK ({nchk} shape/size pairs)')


def main():
    root = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent / 'OUT_chem_atlas' / 'atlas')
    rows = []
    for xyz in sorted(root.glob('**/init.xyz')):
        pos, Z = load_xyz(xyz)
        c = hydride_counts_from_coords(pos, Z)
        rel = xyz.parent.relative_to(root)
        c['id'] = str(rel)
        c['folder_tier'] = rel.parts[0] if rel.parts else ''
        (xyz.parent / 'hydride_counts.json').write_text(json.dumps(c, indent=2) + '\n')
        rows.append(c)
        print(f"{c['id']:40s}  N={c['natoms']:4d}  SiH={c['SiH']:3d} SiH2={c['SiH2']:3d} SiH3={c['SiH3']:3d}  CH={c['CH']:3d} CH2={c['CH2']:3d} CH3={c['CH3']:3d}")
    if not rows:
        raise FileNotFoundError(f'no init.xyz under {root}')
    check_si_c_parity(rows)
    check_td_about_origin(rows, root)
    check_not_rod(rows, root)
    check_mol2_no_lvs(root)
    check_rings(rows, root)
    relax_recs = check_relax(rows, root)
    write_morphology_gallery(rows, root)
    write_l1_ring_gallery(root)
    md = ['# Hydride groups (distance cutoffs Si–H 1.70 Å, C–H 1.25 Å)', '',
          'Wulff: **cube** {100} → XH₂; **octahedron** {111} → XH; **truncated_octahedron** mixed; **rhombic_dodecahedron** {110}.',
          'Si and C share the same cut in lattice units (only `a` differs); report fails if N or hydride counts disagree.', '',
          '| id | N | size | SiH | SiH2 | SiH3 | CH | CH2 | CH3 |',
          '|---|---:|---|---:|---:|---:|---:|---:|---:|']
    for c in rows:
        md.append(f"| `{c['id']}` | {c['natoms']} | {c['folder_tier']} | {c['SiH']} | {c['SiH2']} | {c['SiH3']} | {c['CH']} | {c['CH2']} | {c['CH3']} |")
    md += ['', 'Folder tiers: L0_ref cages; L1_dft nLat=0.85 cube+octa (+5ring/7ring); L2_dftb nLat=2; L3_ff nLat=3.',
           'L1 truncated/rhombic omitted: at this nLat they occupy the same sites as cube/octa.',
           'Visual: [`_visual/gallery_001.png`](_visual/gallery_001.png) · [`gallery_iso.png`](_visual/gallery_iso.png) · [`gallery_3d_L1_cube_octa.png`](_visual/gallery_3d_L1_cube_octa.png) · [`gallery_L1_rings.png`](_visual/gallery_L1_rings.png).',
           '',
           '## Where to look',
           '',
           'Browser: open `L1_dft/` (flat `*_relaxed.mol2`) or this `atlas/` folder. Nested `shape/C/` dirs have 0 images until you enter them.',
           'Policy: [`doc/Topics/FTIR_Nanocrystals/ChemAtlas_MMFF_relax.md`](../../../../doc/Topics/FTIR_Nanocrystals/ChemAtlas_MMFF_relax.md).',
           '',
           '## MMFF surface-nonbond relax (L0 + L1)',
           '',
           '| id | fmax | steps | n_surf | n_bulk | min H···H (Å) | conv |',
           '|---|---:|---:|---:|---:|---:|---|']
    for d in relax_recs:
        hh = d.get('hh_min', float('nan'))
        md.append(f"| `{d['id']}` | {float(d['fmax']):.3e} | {d.get('n_steps')} | {d.get('n_surf')} | {d.get('n_bulk')} | {hh:.3f} | {d.get('converged')} |")
    md += ['', 'L2/L3 are unrelaxed. Init for QM: `relaxed.xyz` (L0/L1) or `init.xyz` (L2/L3).']
    (root / 'hydride_report.md').write_text('\n'.join(md) + '\n')
    print(f'wrote {root / "hydride_report.md"}')

if __name__ == '__main__':
    main()
