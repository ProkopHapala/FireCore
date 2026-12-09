#!/usr/bin/env node
/// Generate {111}-silyl passivation examples into OUT_passivation_strain (supplement to {100} series).
/// SiH → Si–SiH₃ on monohydride faces; optional H-clip join of neighboring silyls → SiH₂–SiH₂ bridges.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { loadMMParams, buildCrystalFromCIFText, getHeavyZ, generateNanocrystal, mulberry32, defaultArgs, classifySurfaceCounts } from '../../web/molgui_webgpu/Nanocrystals.js';
import { toMol2String, toXYZString } from '../../web/molgui_webgpu/MoleculeIO.js';
import { runRingsOnMol } from '../../web/common_js/Graph.js';
import { exportCrystalSvg, bondsForSvgMol } from '../../web/common_js/nanocrystalSvg.js';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const REPO = path.resolve(__dirname, '../..');
const OUT = path.join(__dirname, 'OUT_passivation_strain');
const resourceDir = path.join(REPO, 'cpp/common_resources');
const cif = path.join(resourceDir, 'crystals/Si-sym.cif');

const CASES = [
    { id: 'octahedron_H', label: 'octa {111} H (monohydride)', note: 'Pristine {111} SiH. Baseline for silyl111.', shape: 'octahedron', silyl111Prob: 0, fuseProb: 0 },
    { id: 'octahedron_silyl111', label: 'octa {111} Si–SiH₃', note: 'Each {111} SiH → Si–SiH₃. Steric silyl clash → tensile.', shape: 'octahedron', silyl111Prob: 1, fuseProb: 0 },
    { id: 'octahedron_silyl111_fuse', label: 'octa {111} SiH₂–SiH₂ join', note: 'Clip H on neighboring silyls, bond Si–Si → SiH₂–SiH₂ bridges.', shape: 'octahedron', silyl111Prob: 1, fuseProb: 1 },
    { id: 'truncated_octahedron_silyl111', label: 'trunc {111} Si–SiH₃ (keep {100} SiH₂)', note: 'Silylate {111} only; {100} dihydrides untouched.', shape: 'truncated_octahedron', silyl111Prob: 1, fuseProb: 0 },
    { id: 'truncated_octahedron_silyl111_fuse', label: 'trunc {111} SiH₂–SiH₂ join', note: 'Join {111} silyls only (fuseNHMin=3); {100} SiH₂ left.', shape: 'truncated_octahedron', silyl111Prob: 1, fuseProb: 1 },
];

function ringHist(mol) {
    const rings = runRingsOnMol(mol);
    const hist = {};
    for (const len of (rings.ringLens || rings.lengths || [])) hist[len] = (hist[len] || 0) + 1;
    const parts = Object.keys(hist).sort((a, b) => a - b).map(k => `${k}-ring: ${hist[k]}`);
    return { hist, rings: parts.join(', ') || 'none' };
}

function main() {
    fs.mkdirSync(OUT, { recursive: true });
    const cell = buildCrystalFromCIFText(fs.readFileSync(cif, 'utf8'), defaultArgs(resourceDir, { cif }));
    const heavyZ = getHeavyZ(cell);
    const mm = loadMMParams(defaultArgs(resourceDir, { cif }));
    const rows = [];
    for (const c of CASES) {
        const t0 = Date.now();
        const args = defaultArgs(resourceDir, {
            cif, cutMode: 'wulff', wulffShape: c.shape, wulffNLat: 2, caps: 'H', seed: 42,
            resolveClashes: 0, outwardBias: 0, insertProb: 0, collapseProb: 0,
            silyl100Prob: 0, silyl111Prob: c.silyl111Prob, fuseProb: c.fuseProb,
            fuseNHMin: 3, fuseHClashMax: 2.5, fuseSiMax: 5.0,
        });
        Math.random = mulberry32(args.seed);
        const r = generateNanocrystal(args, cell, mm, heavyZ, 1);
        const cnt = classifySurfaceCounts(r.mol, heavyZ);
        const { hist, rings } = ringHist(r.mol);
        const row = {
            id: c.id, label: c.label, note: c.note, shape: c.shape, nLat: 2,
            natoms: r.mol.atoms.length, nFused: r.nFused, nSilyl: r.nSilyl,
            SiH: cnt.nSiH, SiH2: cnt.nSiH2, SiH3: cnt.nSiH3, rings, hist, ms: Date.now() - t0,
        };
        fs.writeFileSync(path.join(OUT, `${c.id}.json`), JSON.stringify(row, null, 2));
        fs.writeFileSync(path.join(OUT, `${c.id}.mol2`), toMol2String(r.mol, { name: c.id }));
        fs.writeFileSync(path.join(OUT, `${c.id}.xyz`), toXYZString(r.mol, { name: c.id }));
        const pack = bondsForSvgMol(r.mol);
        for (const view of ['001', '100', '111']) {
            const svg = exportCrystalSvg({ ...pack, view, title: `${c.id} [${view}]` });
            fs.writeFileSync(path.join(OUT, `${c.id}_${view}.svg`), svg);
        }
        console.log(`[ok] ${c.id}  N=${row.natoms}  nSilyl=${row.nSilyl}  nFused=${row.nFused}  SiH3=${row.SiH3}  SiH2=${row.SiH2}  ${rings}`);
        rows.push(row);
    }
    fs.writeFileSync(path.join(OUT, 'silyl111_index.json'), JSON.stringify({ schema: 'passivation_silyl111_v1', cases: rows }, null, 2));
    console.log(`\nwrote ${rows.length} cases under ${OUT}`);
}

main();
