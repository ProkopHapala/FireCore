import { EditableMolecule } from "./EditableMolecule.js";
import { Vec3 } from "../common_js/Vec3.js";
import { Mat3 } from "../common_js/Mat3.js";


/// Assemble a polymer molecule from monomer tokens and anchor definitions.
export function assemblePolymerFromTokens(tokens, monomers, opts = {}) {
    const _0 = (opts._0 !== undefined) ? (opts._0 | 0) : 1;
    if (!tokens || tokens.length === 0) throw new Error('assemblePolymerFromTokens: tokens is empty');

    const mol = new EditableMolecule();

    const pos = new Vec3(0, 0, 0);
    let prev = null;
    let prevTailId = -1;

    const _getParsedPos = (parsed, i) => {
        const i3 = (i | 0) * 3;
        return new Vec3(parsed.pos[i3], parsed.pos[i3 + 1], parsed.pos[i3 + 2]);
    };

    for (let i = 0; i < tokens.length; i++) {
        const key = tokens[i];
        if (!key) continue;
        const rec = monomers[key];
        if (!rec || !rec.parsed) throw new Error(`assemblePolymerFromTokens: missing monomer '${key}' or its parsed data`);
        if (!rec.anchors || rec.anchors.length < 2) throw new Error(`assemblePolymerFromTokens: monomer '${key}' missing anchors [head,tail] (1-based)`);

        if (!prev) {
            const ids = mol.appendParsedSystem(rec.parsed, { pos });
            const iTail = ((rec.anchors[1] | 0) - _0);
            if (iTail < 0 || iTail >= ids.length) throw new Error(`assemblePolymerFromTokens: tail anchor out of range for '${key}' iTail=${iTail}`);
            prevTailId = ids[iTail];
            prev = rec;
        } else {
            const lv = (rec.parsed.lvec && rec.parsed.lvec[1]) ? rec.parsed.lvec[1] : null;
            if (lv) {
                if (!(lv instanceof Vec3)) throw new Error('assemblePolymerFromTokens: parsed.lvec must be Vec3[3]');
                const iHead = ((rec.anchors[0] | 0) - _0);
                if (iHead < 0 || iHead >= rec.parsed.types.length) throw new Error(`assemblePolymerFromTokens: head anchor out of range for '${key}' iHead=${iHead}`);
                const iPrevTail = mol.getAtomIndex(prevTailId);
                if (iPrevTail < 0) throw new Error('assemblePolymerFromTokens: prevTailId not found');
                const pTail = mol.atoms[iPrevTail].pos;
                const pHeadLocal = _getParsedPos(rec.parsed, iHead);
                const pHeadPlus = pHeadLocal.clone().add(pos).add(lv);
                const pHeadMinus = pHeadLocal.clone().add(pos).sub(lv);
                const dPlus = pTail.dist2(pHeadPlus);
                const dMinus = pTail.dist2(pHeadMinus);
                if (dMinus < dPlus) pos.sub(lv);
                else pos.add(lv);
            }
            const ids = mol.appendParsedSystem(rec.parsed, { pos });
            const iHead = ((rec.anchors[0] | 0) - _0);
            const iTail = ((rec.anchors[1] | 0) - _0);
            if (iHead < 0 || iHead >= ids.length) throw new Error(`assemblePolymerFromTokens: head anchor out of range for '${key}' iHead=${iHead}`);
            if (iTail < 0 || iTail >= ids.length) throw new Error(`assemblePolymerFromTokens: tail anchor out of range for '${key}' iTail=${iTail}`);
            const headId = ids[iHead];
            mol.addBond(prevTailId, headId);
            prevTailId = ids[iTail];
            prev = rec;
        }
    }

    return mol;
}

/// Attach a parsed group to backbone markers X/Y (installs bonds and removes markers).
export function attachGroupByMarker(mol, groupParsed, markerX = 'Xe', markerY = 'He', opts = {}) {
    const maxIter = (opts.maxIter !== undefined) ? (opts.maxIter | 0) : 10000;
    const zX = EditableMolecule.asZ(markerX);
    const zY = EditableMolecule.asZ(markerY);
    const groupMarkerX = (opts.groupMarkerX !== undefined) ? opts.groupMarkerX : markerX;
    const groupMarkerY = (opts.groupMarkerY !== undefined) ? opts.groupMarkerY : markerY;
    const zGX = EditableMolecule.asZ(groupMarkerX);
    const zGY = EditableMolecule.asZ(groupMarkerY);
    if (!groupParsed || !groupParsed.pos || !groupParsed.types || !groupParsed.bonds) throw new Error('attachGroupByMarker: groupParsed must have pos/types/bonds');
    const gPairs = _findMarkerPairsParsed(groupParsed, zGX, zGY);
    if (gPairs.length !== 1) throw new Error(`attachGroupByMarker: group must have exactly one marker pair, got ${gPairs.length}`);
    const gind = gPairs[0];

    const pairs0 = _findMarkerPairsMol(mol, zX, zY);
    if (pairs0.length === 0) throw new Error(`attachGroupByMarker: backbone has no marker pairs X='${markerX}' Y='${markerY}'`);

    let it = 0;
    while (it < maxIter) {
        it++;
        const pairs = _findMarkerPairsMol(mol, zX, zY);
        if (pairs.length === 0) break;

        const bind = pairs[0];
        const R = _computeMarkerAttachRotation(mol, groupParsed, bind, gind, zX, zY, zGX, zGY);

        const Xb = mol.atoms[mol.getAtomIndex(bind.xId)].pos;
        const A2 = _getParsedPos(groupParsed.pos, gind[2]);
        const tr = _transformParsed(groupParsed, R, Xb, A2);
        const removed = _removeAtomsFromParsed(tr, new Set([gind[0], gind[1]]));
        const idxAnchorGroup = removed.oldToNew[gind[2]];
        if (idxAnchorGroup < 0) throw new Error('attachGroupByMarker: group anchor unexpectedly removed');

        const ids = mol.appendParsedSystem(removed, { pos: new Vec3(0, 0, 0) });
        const groupAnchorId = ids[idxAnchorGroup];
        if (groupAnchorId === undefined) throw new Error('attachGroupByMarker: groupAnchorId missing after append');
        mol.addBond(bind.aId, groupAnchorId);

        mol.removeAtomById(bind.xId);
        mol.removeAtomById(bind.yId);
    }
    if (it >= maxIter) throw new Error(`attachGroupByMarker: exceeded maxIter=${maxIter}`);
}

/// Append another EditableMolecule by exporting its parsed data and reusing appendParsedSystem.
export function appendMolecule(mol, otherMol, opts = {}) {
    if (!otherMol || !otherMol.exportAsParsed) throw new Error('appendMolecule: otherMol must be EditableMolecule with exportAsParsed');
    const parsed = otherMol.exportAsParsed();
    return mol.appendParsedSystem(parsed, opts);
}

/// Attach another EditableMolecule via marker matching (exports parsed first).
export function attachMoleculeByMarker(mol, otherMol, markerX = 'Xe', markerY = 'He', opts = {}) {
    if (!otherMol || !otherMol.exportAsParsed) throw new Error('attachMoleculeByMarker: otherMol must be EditableMolecule with exportAsParsed');
    const parsed = otherMol.exportAsParsed();
    return attachGroupByMarker(mol, parsed, markerX, markerY, opts);
}

/// Attach another EditableMolecule via directional frame (exports parsed first).
export function attachMoleculeByDirection(mol, otherMol, capAtom, params = {}) {
    if (!otherMol || !otherMol.exportAsParsed) throw new Error('attachMoleculeByDirection: otherMol must be EditableMolecule with exportAsParsed');
    const parsed = otherMol.exportAsParsed();
    return attachParsedByDirection(mol, capAtom, parsed, params);
}

/// Attach parsed fragment to a cap atom following forward/up references.
export function attachParsedByDirection(mol, capAtom, groupParsed, params = {}) {
    const capId = capAtom | 0;
    const iCap = mol.getAtomIndex(capId);
    if (iCap < 0) throw new Error(`attachParsedByDirection: capAtom not found id=${capAtom}`);
    if (!groupParsed || !groupParsed.pos || !groupParsed.types || !groupParsed.bonds) throw new Error('attachParsedByDirection: groupParsed must have pos/types/bonds');

    const cap = mol.atoms[iCap];
    if (!cap.bonds || cap.bonds.length === 0) throw new Error('attachParsedByDirection: capAtom has no neighbors');

    const backId = (params.backAtom !== undefined) ? (params.backAtom | 0) : (() => {
        const ib = cap.bonds[0];
        const b = mol.bonds[ib];
        b.ensureIndices(mol);
        return mol.atoms[b.other(iCap)].id;
    })();
    const iBack = mol.getAtomIndex(backId);
    if (iBack < 0) throw new Error(`attachParsedByDirection: backAtom not found id=${backId}`);

    const upId = (params.upAtom !== undefined) ? (params.upAtom | 0) : backId;
    const iUp = mol.getAtomIndex(upId);
    if (iUp < 0) throw new Error(`attachParsedByDirection: upAtom not found id=${upId}`);

    const forwardRef = (params.forwardRef !== undefined) ? params.forwardRef : 0;
    const upRef = (params.upRef !== undefined) ? params.upRef : 1;
    const anchorRef = (params.anchorRef !== undefined) ? params.anchorRef : 2;
    const twist = (params.twist !== undefined) ? +params.twist : 0.0;
    const zBack = (params.zBack !== undefined) ? params.zBack : 6;

    const iForward = forwardRef | 0;
    const iUpRef = upRef | 0;
    const iAnchor = anchorRef | 0;
    const pAnchor = _getParsedPos(groupParsed.pos, iAnchor);
    const pForward = _getParsedPos(groupParsed.pos, iForward);
    const pUp = _getParsedPos(groupParsed.pos, iUpRef);
    const fg = pForward.clone().sub(pAnchor).normalize();
    const ug = pUp.clone().sub(pAnchor).normalize();

    const Xb = mol.atoms[iCap].pos;
    const Ab = mol.atoms[iBack].pos;
    const Ub = mol.atoms[iUp].pos;
    const fb = Ab.clone().sub(Xb).normalize();
    const ub = Ub.clone().sub(Xb).normalize();

    let R = Mat3.fromForwardUp(fb, ub);
    const Mg = Mat3.fromForwardUp(fg, ug);
    R = Mat3.mul(R, Mg.clone().transpose());
    if (Math.abs(twist) > 1e-12) R = Mat3.rotateAroundForward(R, twist);

    const tr = _transformParsed(groupParsed, R, Xb, pAnchor);
    const ids = mol.appendParsedSystem(tr, { pos: new Vec3(0, 0, 0) });
    mol.addBond(capId, ids[iForward]);
    if (zBack > 0) mol.addBond(backId, ids[iAnchor]);
    return ids;
}

/// Replicate molecule over lattice repeats (nrep[3]) updating lvec.
export function replicateMolecule(mol, nrep, lvec = null) {
    mol._assertUnlocked('replicate');
    const nx = (nrep[0] | 0);
    const ny = (nrep[1] | 0);
    const nz = (nrep[2] | 0);
    const nxyz = nx * ny * nz;
    if (nxyz <= 1) return;
    const lv = lvec || mol.lvec;
    if (!lv || lv.length < 3) throw new Error('replicate: lattice vectors (lvec) required');

    const oldAtoms = mol.atoms.slice();
    const oldBonds = mol.bonds.slice();
    const na = oldAtoms.length;

    for (let iz = 0; iz < nz; iz++) {
        for (let iy = 0; iy < ny; iy++) {
            for (let ix = 0; ix < nx; ix++) {
                if (ix === 0 && iy === 0 && iz === 0) continue;
                const shift = new Vec3();
                shift.addMul(lv[0], ix);
                shift.addMul(lv[1], iy);
                shift.addMul(lv[2], iz);

                const idMap = new Map();
                for (let i = 0; i < na; i++) {
                    const a = oldAtoms[i];
                    const newId = mol.addAtom(a.pos.x + shift.x, a.pos.y + shift.y, a.pos.z + shift.z, a.Z);
                    const iNew = mol.getAtomIndex(newId);
                    mol.atoms[iNew].atype = a.atype;
                    mol.atoms[iNew].charge = a.charge;
                    idMap.set(a.id, newId);
                }
                for (let i = 0; i < oldBonds.length; i++) {
                    const b = oldBonds[i];
                    mol.addBond(idMap.get(b.aId), idMap.get(b.bId), b.order, b.type);
                }
            }
        }
    }
    mol.lvec = [
        lv[0].clone().mulScalar(nx),
        lv[1].clone().mulScalar(ny),
        lv[2].clone().mulScalar(nz)
    ];
    mol._touchTopo();
}

// --- Bridge utilities (moved from ScriptRunner) ---

export function collapseBridgeAt(mol, idBridge) {
    if (!mol || !mol.atoms) throw new Error('collapse_bridge_at: molecule missing');
    const iBridge = mol.getAtomIndex(idBridge);
    if (iBridge < 0) throw new Error(`collapse_bridge_at: atom id=${idBridge} not found`);
    const a = mol.atoms[iBridge];
    if (!a) throw new Error(`collapse_bridge_at: atom missing at index ${iBridge}`);
    const neighIds = [];
    const hydIds = [];
    for (const ib of a.bonds) {
        const b = mol.bonds[ib];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(iBridge);
        if (jb < 0 || jb >= mol.atoms.length) continue;
        const nb = mol.atoms[jb];
        if (!nb) continue;
        if (nb.Z === 1) hydIds.push(nb.id);
        else neighIds.push(nb.id);
    }
    if (neighIds.length !== 2) throw new Error(`collapse_bridge_at: expected 2 non-H neighbors, got ${neighIds.length}`);
    if (neighIds[0] === neighIds[1]) throw new Error('collapse_bridge_at: neighbors identical, cannot collapse');
    for (const hid of hydIds) mol.removeAtomById(hid);
    mol.removeAtomById(idBridge);
    const i0 = mol.getAtomIndex(neighIds[0]);
    const i1 = mol.getAtomIndex(neighIds[1]);
    if (i0 < 0 || i1 < 0) throw new Error('collapse_bridge_at: neighbor atom missing after removal');
    let alreadyBonded = false;
    for (const ib of mol.atoms[i0].bonds) {
        const b = mol.bonds[ib];
        if (!b) continue;
        b.ensureIndices(mol);
        const ja = b.other(i0);
        if (ja < 0 || ja >= mol.atoms.length) continue;
        if (mol.atoms[ja].id === neighIds[1]) { alreadyBonded = true; break; }
    }
    if (!alreadyBonded) mol.addBond(neighIds[0], neighIds[1]);
    mol.packHeaviesThenH();
    mol.assertBondTopology('collapseBridgeAt');
    return neighIds;
}

export function collapseBridgeRandom(mol) {
    if (!mol || !mol.selection) throw new Error('collapse_bridge: selection missing');
    if (mol.selection.size === 0) throw new Error('collapse_bridge: selection empty');
    const ids = Array.from(mol.selection);
    const pick = Math.floor(Math.random() * ids.length);
    return collapseBridgeAt(mol, ids[pick]);
}

export function collapseAllBridges(mol, opts = {}) {
    const collapseRound = (requireH2) => {
        const nsel = mol.selectBridgeCandidates ? mol.selectBridgeCandidates({ requireH2 }) : 0;
        let nCollapsed = 0;
        for (let i = 0; i < nsel; i++) {
            const ids = Array.from(mol.selection);
            if (ids.length === 0) break;
            const pick = Math.floor(Math.random() * ids.length);
            collapseBridgeAt(mol, ids[pick]);
            nCollapsed++;
            if (mol.selectBridgeCandidates) mol.selectBridgeCandidates({ requireH2 });
            if (mol.selection.size === 0) break;
        }
        return nCollapsed;
    };
    let total = 0;
    total += collapseRound(true);
    total += collapseRound(false);
    return total;
}

export function insertBridge(mol, aId, bId, params = {}) {
    if (!mol || !mol.atoms) throw new Error('insert_bridge: molecule missing');
    const dbg = params.dbg || (()=>{});
    const ia = mol.getAtomIndex(aId);
    const ib = mol.getAtomIndex(bId);
    if (ia < 0 || ib < 0) throw new Error('insert_bridge: atom not found');
    const pa = mol.atoms[ia].pos;
    const pb = mol.atoms[ib].pos;
    const bondId = mol._findBondId(ia, ib);
    if (bondId === null) throw new Error('insert_bridge: no bond between given atoms');
    mol.removeBondById(bondId);
    const mid = new Vec3().setAdd(pa, pb).mulScalar(0.5);
    const dir = new Vec3().setSub(pb, pa);
    const L = dir.normalize();
    if (L < 1e-12) throw new Error('insert_bridge: zero-length bond');
    const upA = mol._sumHydrogenDirs(ia);
    const upB = mol._sumHydrogenDirs(ib);
    const up = new Vec3().setAdd(upA, upB);
    let upLen = up.normalize();
    if (upLen < 1e-6) {
        up.set(Math.abs(dir.x) < 0.9 ? 1 : 0, Math.abs(dir.x) < 0.9 ? 0 : 1, 0);
        up.setCross(dir, up).normalize();
    }
    const upOffset = (params.upOffsetFactor !== undefined ? +params.upOffsetFactor : 0.5) * L;
    const cPos = new Vec3().setAdd(mid, new Vec3().setV(up).mulScalar(upOffset));
    const side = new Vec3().setCross(dir, up);
    if (side.normalize() < 1e-12) {
        side.set(Math.abs(up.x) < 0.9 ? 1 : 0, Math.abs(up.x) < 0.9 ? 0 : 1, 0);
        side.setCross(dir, side).normalize();
    }
    const hDist = (params.hDist !== undefined) ? +params.hDist : 1.09;
    const hUpOffset = (params.hUpOffsetFactor !== undefined) ? +params.hUpOffsetFactor : 0.5 * L;
    const cId = mol.addAtom(cPos.x, cPos.y, cPos.z, 6);
    if (!(cId >= 0)) throw new Error('insert_bridge: failed to add carbon');
    mol.addBond(aId, cId);
    mol.addBond(cId, bId);
    dbg(`[insert_bridge] c=${cId} dir=(${dir.x.toFixed(3)},${dir.y.toFixed(3)},${dir.z.toFixed(3)}) up=(${up.x.toFixed(3)},${up.y.toFixed(3)},${up.z.toFixed(3)}) side=(${side.x.toFixed(3)},${side.y.toFixed(3)},${side.z.toFixed(3)})`);
    if (params.addHydrogens !== false) {
        const base = new Vec3().setAdd(cPos, new Vec3().setV(up).mulScalar(hUpOffset));
        const h1p = new Vec3().setAdd(base, new Vec3().setV(side).mulScalar(hDist));
        const h2p = new Vec3().setAdd(base, new Vec3().setV(side).mulScalar(-hDist));
        const h1 = mol.addAtom(h1p.x, h1p.y, h1p.z, 1);
        const h2 = mol.addAtom(h2p.x, h2p.y, h2p.z, 1);
        if (!(h1 >= 0 && h2 >= 0)) throw new Error('insert_bridge: failed to add hydrogens');
        mol.addBond(cId, h1);
        mol.addBond(cId, h2);
        dbg(`[insert_bridge] h1=${h1} h2=${h2}`);
    }
    mol.packHeaviesThenH();
    mol.assertBondTopology('insertBridge');
    return cId;
}

export function insertBridgeRandom(mol, params = {}) {
    if (!mol || !mol.atoms) throw new Error('insert_bridge_random: molecule missing');
    const z = (params.z !== undefined) ? (params.z | 0) : 6;
    const minHeavy = (params.minHeavy !== undefined) ? params.minHeavy | 0 : 3;
    const minHyd = (params.minHyd !== undefined) ? params.minHyd | 0 : 1;
    const surfaceFilter = (typeof params.surfaceFilter === 'function') ? params.surfaceFilter : null;
    const candidates = [];
    for (let ib = 0; ib < mol.bonds.length; ib++) {
        const b = mol.bonds[ib];
        if (!b) continue;
        b.ensureIndices(mol);
        const ia = b.a;
        const ja = b.b;
        const a = mol.atoms[ia];
        const c = mol.atoms[ja];
        if (!a || !c) continue;
        if ((a.Z | 0) !== z || (c.Z | 0) !== z) continue;
        if (surfaceFilter && (!surfaceFilter(mol, ia, a) || !surfaceFilter(mol, ja, c))) continue;
        const stA = mol._atomHeavyHydCounts(ia);
        const stB = mol._atomHeavyHydCounts(ja);
        const okA = (stA.heavy >= minHeavy) && (stA.hyd >= minHyd);
        const okB = (stB.heavy >= minHeavy) && (stB.hyd >= minHyd);
        if (okA && okB) candidates.push({ aId: a.id, bId: c.id });
    }
    if (candidates.length === 0) throw new Error('insert_bridge_random: no candidate bonds found');
    const pick = (params.pickIndex !== undefined) ? (params.pickIndex | 0) : Math.floor(Math.random() * candidates.length);
    if (pick < 0 || pick >= candidates.length) throw new Error(`insert_bridge_random: pickIndex out of range (0..${candidates.length - 1})`);
    const chosen = candidates[pick];
    const dbg = (msg)=>{};
    return insertBridge(mol, chosen.aId, chosen.bId, { ...params, dbg });
}

/// H neighbor atom ids for atom index ia.
function hydrogenNeighborIds(mol, ia) {
    const out = [];
    const a = mol.atoms[ia | 0];
    if (!a) return out;
    for (const ib of a.bonds) {
        const b = mol.bonds[ib | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(ia) | 0;
        if (jb < 0 || jb >= mol.atoms.length) continue;
        if ((mol.atoms[jb].Z | 0) === 1) out.push(mol.atoms[jb].id);
    }
    return out;
}

function heavyHeavyBonded(mol, ia, ib, heavyZ = 14) {
    const hz = heavyZ | 0;
    for (const bid of mol.atoms[ia | 0].bonds || []) {
        const b = mol.bonds[bid | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(ia) | 0;
        if (jb !== (ib | 0)) continue;
        if ((mol.atoms[jb].Z | 0) === hz) return true;
    }
    return false;
}

function shareHeavyNeighbor(mol, ia, ib, heavyZ = 14) {
    const hz = heavyZ | 0;
    const neighB = new Set();
    for (const bid of mol.atoms[ib | 0].bonds || []) {
        const b = mol.bonds[bid | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(ib) | 0;
        if (jb < 0) continue;
        if ((mol.atoms[jb].Z | 0) === hz) neighB.add(jb);
    }
    for (const bid of mol.atoms[ia | 0].bonds || []) {
        const b = mol.bonds[bid | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const ja = b.other(ia) | 0;
        if (neighB.has(ja)) return true;
    }
    return false;
}

/// Surface hydride clash sites: heavy Z, ≥ nHMin hydrogens, not bulk-coordinated. nHMin=2 matches SiH₂ and SiH₃.
export function isHydrideClashSite(mol, ia, heavyZ = 14, opts = {}) {
    const a = mol.atoms[ia | 0];
    if (!a || (a.Z | 0) !== (heavyZ | 0)) return false;
    const surfaceFilter = opts.surfaceFilter ?? null;
    if (surfaceFilter && !surfaceFilter(mol, ia, a)) return false;
    const nHMin = (opts.nHMin !== undefined) ? (opts.nHMin | 0) : 2;
    let nH = 0, nHeavySame = 0;
    const hz = heavyZ | 0;
    for (const ib of a.bonds) {
        const b = mol.bonds[ib | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(ia) | 0;
        const nb = mol.atoms[jb];
        if (!nb) continue;
        const z = nb.Z | 0;
        if (z === 1) nH++;
        else if (z === hz) nHeavySame++;
    }
    return nH >= nHMin && nHeavySame < 4;
}

/// Surface SiH2-like sites: heavy Z, exactly 2 H, not bulk-coordinated.
export function isSiH2SurfaceSite(mol, ia, heavyZ = 14, surfaceFilter = null) {
    if (!isHydrideClashSite(mol, ia, heavyZ, { surfaceFilter, nHMin: 2 })) return false;
    return hydrogenNeighborIds(mol, ia).length === 2;
}

/// Pairs of separate surface SiH₂/SiH₃ groups with a close inter-group H–H contact (not yet Si–Si bonded).
/// Skips geminal pairs (two -SiH₃ on the same parent) — those would close a 3-ring.
export function enumerateSiH2ClashPairs(mol, opts = {}) {
    if (!mol || !mol.atoms) throw new Error('enumerateSiH2ClashPairs: molecule missing');
    const heavyZ = (opts.heavyZ !== undefined) ? (opts.heavyZ | 0) : 14;
    const hClashMax = (opts.hClashMax !== undefined) ? +opts.hClashMax : 2.0;
    const siMax = (opts.siMax !== undefined) ? +opts.siMax : 4.5;
    const nHMin = (opts.nHMin !== undefined) ? (opts.nHMin | 0) : 2;
    if (!(hClashMax > 0)) throw new Error(`enumerateSiH2ClashPairs: hClashMax must be >0, got ${hClashMax}`);
    if (!(siMax > 0)) throw new Error(`enumerateSiH2ClashPairs: siMax must be >0, got ${siMax}`);
    const surfaceFilter = (typeof opts.surfaceFilter === 'function') ? opts.surfaceFilter : null;
    const sites = [];
    for (let ia = 0; ia < mol.atoms.length; ia++) {
        if (!isHydrideClashSite(mol, ia, heavyZ, { surfaceFilter, nHMin })) continue;
        sites.push({ ia, id: mol.atoms[ia].id });
    }
    const pairs = [];
    for (let u = 0; u < sites.length; u++) {
        for (let v = u + 1; v < sites.length; v++) {
            const ia = sites[u].ia | 0, ib = sites[v].ia | 0;
            if (heavyHeavyBonded(mol, ia, ib, heavyZ)) continue;
            if (shareHeavyNeighbor(mol, ia, ib, heavyZ)) continue; // geminal SiH3+SiH3 on one parent → 3-ring
            const dSi = atomDist(mol.atoms[ia], mol.atoms[ib]);
            if (!(dSi < siMax)) continue;
            const hA = hydrogenNeighborIds(mol, ia);
            const hB = hydrogenNeighborIds(mol, ib);
            if (hA.length < nHMin || hB.length < nHMin) continue;
            let best = null;
            for (const idA of hA) {
                const iA = mol.getAtomIndex(idA);
                if (iA < 0) continue;
                for (const idB of hB) {
                    const iB = mol.getAtomIndex(idB);
                    if (iB < 0) continue;
                    const dHH = atomDist(mol.atoms[iA], mol.atoms[iB]);
                    if (dHH < hClashMax && (!best || dHH < best.dHH)) best = { siA: sites[u].id, siB: sites[v].id, hA: idA, hB: idB, dHH, dSi };
                }
            }
            if (best) pairs.push(best);
        }
    }
    pairs.sort((a, b) => a.dHH - b.dHH);
    return pairs;
}

/// Surface SiH-like sites: heavy Z, exactly 1 H, not bulk-coordinated ({111} monohydride).
export function isSiHSurfaceSite(mol, ia, heavyZ = 14, surfaceFilter = null) {
    if (!isHydrideClashSite(mol, ia, heavyZ, { surfaceFilter, nHMin: 1 })) return false;
    return hydrogenNeighborIds(mol, ia).length === 1;
}

/// Replace the single H on surface XH ({111} monohydride) with -XH₃ → X–XH₃.
export function attachSilylOnSiH(mol, mm, opts = {}) {
    if (!mol || !mol.atoms) throw new Error('attachSilylOnSiH: molecule missing');
    if (!mm) throw new Error('attachSilylOnSiH: mmParams required');
    const heavyZ = (opts.heavyZ !== undefined) ? (opts.heavyZ | 0) : 14;
    const prob = (opts.prob !== undefined) ? +opts.prob : 1;
    if (!(prob >= 0 && prob <= 1)) throw new Error(`attachSilylOnSiH: prob must be in [0,1], got ${prob}`);
    const typeName = heavyZ === 14 ? 'Si' : (heavyZ === 6 ? 'C' : null);
    if (!typeName) throw new Error(`attachSilylOnSiH: unsupported heavyZ=${heavyZ}`);
    const bt = mm.getBondL0(heavyZ, heavyZ);
    const rBond = (bt && bt.l0 > 0) ? bt.l0 : (heavyZ === 14 ? 2.35 : 1.54);
    const surfaceFilter = (typeof opts.surfaceFilter === 'function') ? opts.surfaceFilter : null;
    const sites = [];
    for (let ia = 0; ia < mol.atoms.length; ia++) {
        if (!isSiHSurfaceSite(mol, ia, heavyZ, surfaceFilter)) continue;
        sites.push({ id: mol.atoms[ia].id });
    }
    let nSites = 0, nSilyl = 0;
    for (const s of sites) {
        if (Math.random() >= prob) continue;
        const ia0 = mol.getAtomIndex(s.id);
        if (ia0 < 0) continue;
        const hIds = hydrogenNeighborIds(mol, ia0);
        if (hIds.length !== 1) throw new Error(`attachSilylOnSiH: site ${s.id} has ${hIds.length} H, need 1`);
        nSites++;
        const hid = hIds[0];
        const iP = mol.getAtomIndex(s.id);
        const iH = mol.getAtomIndex(hid);
        if (iP < 0 || iH < 0) throw new Error(`attachSilylOnSiH: parent or H missing (parent=${s.id} H=${hid})`);
        const parent = mol.atoms[iP];
        const dir = new Vec3().setSub(mol.atoms[iH].pos, parent.pos);
        if (!(dir.normalize() > 0)) throw new Error('attachSilylOnSiH: zero X–H direction');
        mol.removeAtomById(hid);
        const p = parent.pos;
        const sid = mol.addAtom(p.x + dir.x * rBond, p.y + dir.y * rBond, p.z + dir.z * rBond, heavyZ);
        mol.setAtomTypeByName(sid, typeName, mm);
        mol.addBond(s.id, sid);
        mol.selection.clear();
        mol.selection.add(sid);
        const cap = mol.addCappingAtoms(mm, 'H', { onlySelection: true, bBond: true, resolveClashes: false, outwardBias: 0 });
        if ((cap.nAdded | 0) !== 3) throw new Error(`attachSilylOnSiH: expected 3 H on new XH₃, got ${cap.nAdded}`);
        nSilyl++;
    }
    mol.packHeaviesThenH();
    mol.assertBondTopology('attachSilylOnSiH');
    return { nSites, nSilyl };
}

/// Replace H on surface XH₂ (exactly 2 H) with -XH₃. {100} dihydride → silyl. nHReplace=1 leaves XH(XH₃); =2 gives X(XH₃)₂.
export function attachSilylOnSiH2(mol, mm, opts = {}) {
    if (!mol || !mol.atoms) throw new Error('attachSilylOnSiH2: molecule missing');
    if (!mm) throw new Error('attachSilylOnSiH2: mmParams required');
    const heavyZ = (opts.heavyZ !== undefined) ? (opts.heavyZ | 0) : 14;
    const prob = (opts.prob !== undefined) ? +opts.prob : 1;
    if (!(prob >= 0 && prob <= 1)) throw new Error(`attachSilylOnSiH2: prob must be in [0,1], got ${prob}`);
    const nHReplace = (opts.nHReplace !== undefined) ? (opts.nHReplace | 0) : 2;
    if (nHReplace !== 1 && nHReplace !== 2) throw new Error(`attachSilylOnSiH2: nHReplace must be 1 or 2, got ${nHReplace}`);
    const typeName = heavyZ === 14 ? 'Si' : (heavyZ === 6 ? 'C' : null);
    if (!typeName) throw new Error(`attachSilylOnSiH2: unsupported heavyZ=${heavyZ}`);
    const bt = mm.getBondL0(heavyZ, heavyZ);
    const rBond = (bt && bt.l0 > 0) ? bt.l0 : (heavyZ === 14 ? 2.35 : 1.54);
    const surfaceFilter = (typeof opts.surfaceFilter === 'function') ? opts.surfaceFilter : null;
    const sites = [];
    for (let ia = 0; ia < mol.atoms.length; ia++) {
        if (!isSiH2SurfaceSite(mol, ia, heavyZ, surfaceFilter)) continue;
        sites.push({ id: mol.atoms[ia].id });
    }
    let nSites = 0, nSilyl = 0;
    for (const s of sites) {
        if (Math.random() >= prob) continue;
        const ia0 = mol.getAtomIndex(s.id);
        if (ia0 < 0) continue;
        const hIds = hydrogenNeighborIds(mol, ia0);
        if (hIds.length < nHReplace) throw new Error(`attachSilylOnSiH2: site ${s.id} has ${hIds.length} H, need ${nHReplace}`);
        nSites++;
        for (let k = 0; k < nHReplace; k++) {
            const hid = hIds[k];
            const iP = mol.getAtomIndex(s.id);
            const iH = mol.getAtomIndex(hid);
            if (iP < 0 || iH < 0) throw new Error(`attachSilylOnSiH2: parent or H missing (parent=${s.id} H=${hid})`);
            const parent = mol.atoms[iP];
            const dir = new Vec3().setSub(mol.atoms[iH].pos, parent.pos);
            if (!(dir.normalize() > 0)) throw new Error('attachSilylOnSiH2: zero X–H direction');
            mol.removeAtomById(hid);
            const p = parent.pos;
            const sid = mol.addAtom(p.x + dir.x * rBond, p.y + dir.y * rBond, p.z + dir.z * rBond, heavyZ);
            mol.setAtomTypeByName(sid, typeName, mm);
            mol.addBond(s.id, sid);
            mol.selection.clear();
            mol.selection.add(sid);
            const cap = mol.addCappingAtoms(mm, 'H', { onlySelection: true, bBond: true, resolveClashes: false, outwardBias: 0 });
            if ((cap.nAdded | 0) !== 3) throw new Error(`attachSilylOnSiH2: expected 3 H on new XH₃, got ${cap.nAdded}`);
            nSilyl++;
        }
    }
    mol.packHeaviesThenH();
    mol.assertBondTopology('attachSilylOnSiH2');
    return { nSites, nSilyl };
}

/// Remove clashing H pair and bond the two Si (dehydrogenative SiH2+SiH2 → Si–Si).
export function fuseSiH2ClashPair(mol, pair) {
    if (!mol || !mol.atoms) throw new Error('fuseSiH2ClashPair: molecule missing');
    if (!pair || pair.siA === undefined || pair.siB === undefined) throw new Error('fuseSiH2ClashPair: pair {siA, siB, hA, hB} required');
    const { siA, siB, hA, hB } = pair;
    const iA = mol.getAtomIndex(siA | 0);
    const iB = mol.getAtomIndex(siB | 0);
    if (iA < 0 || iB < 0) throw new Error(`fuseSiH2ClashPair: Si atom missing siA=${siA} siB=${siB}`);
    if (heavyHeavyBonded(mol, iA, iB, mol.atoms[iA].Z | 0)) throw new Error(`fuseSiH2ClashPair: Si–Si bond already exists (${siA}, ${siB})`);
    const hidA = hA | 0, hidB = hB | 0;
    if (mol.getAtomIndex(hidA) < 0 || mol.getAtomIndex(hidB) < 0) throw new Error(`fuseSiH2ClashPair: H atom missing hA=${hidA} hB=${hidB}`);
    mol.removeAtomById(hidA);
    mol.removeAtomById(hidB);
    if (mol.getAtomIndex(siA | 0) < 0 || mol.getAtomIndex(siB | 0) < 0) throw new Error('fuseSiH2ClashPair: Si atom removed unexpectedly');
    mol.addBond(siA | 0, siB | 0);
    mol.dirtyExport = true;
    return { siA: siA | 0, siB: siB | 0, removedH: [hidA, hidB] };
}

/// Apply fuseSiH2ClashPair to clash pairs with probability; each Si used at most once per call.
export function fuseSiH2ClashPairs(mol, opts = {}) {
    const prob = (opts.prob !== undefined) ? +opts.prob : 1.0;
    if (!(prob >= 0 && prob <= 1)) throw new Error(`fuseSiH2ClashPairs: prob must be in [0,1], got ${prob}`);
    const pairs = enumerateSiH2ClashPairs(mol, opts);
    const usedSi = new Set();
    let nFused = 0;
    for (const p of pairs) {
        if (Math.random() >= prob) continue;
        if (usedSi.has(p.siA) || usedSi.has(p.siB)) continue;
        if (mol.getAtomIndex(p.siA) < 0 || mol.getAtomIndex(p.siB) < 0) continue;
        fuseSiH2ClashPair(mol, p);
        usedSi.add(p.siA);
        usedSi.add(p.siB);
        nFused++;
    }
    return nFused;
}

function _getParsedPos(parsedPos, i) {
    const i3 = (i | 0) * 3;
    return new Vec3(parsedPos[i3], parsedPos[i3 + 1], parsedPos[i3 + 2]);
}

function _findMarkerPairsMol(mol, zX, zY) {
    const out = [];
    for (let ia = 0; ia < mol.atoms.length; ia++) {
        const a = mol.atoms[ia];
        if (!a || a.Z !== zX) continue;
        const nb = a.bonds;
        for (let ib0 = 0; ib0 < nb.length; ib0++) {
            const ib = nb[ib0] | 0;
            const bnd = mol.bonds[ib];
            if (!bnd) continue;
            bnd.ensureIndices(mol);
            const jb = bnd.other(ia);
            if (jb < 0) continue;
            const nbAtom = mol.atoms[jb];
            if (!nbAtom || nbAtom.Z !== zY) continue;
            const nnb = nbAtom.bonds;
            for (let ic0 = 0; ic0 < nnb.length; ic0++) {
                const ic = nnb[ic0] | 0;
                const b2 = mol.bonds[ic];
                if (!b2) continue;
                b2.ensureIndices(mol);
                const jc = b2.other(jb);
                if (jc < 0 || jc === ia) continue;
                const aId = mol.atoms[jc].id;
                out.push({ xId: a.id, yId: nbAtom.id, aId });
            }
        }
    }
    return out;
}

function _findMarkerPairsParsed(parsed, zX, zY) {
    const out = [];
    const n = parsed.types.length | 0;
    for (let i = 0; i < n; i++) {
        if (parsed.types[i] !== zX) continue;
        for (const [a, b] of parsed.bonds) {
            const ia = a | 0;
            const ib = b | 0;
            if (ia !== i && ib !== i) continue;
            const j = (ia === i) ? ib : ia;
            if ((parsed.types[j] | 0) !== zY) continue;
            for (const [c, d] of parsed.bonds) {
                const ic = c | 0;
                const id = d | 0;
                if (ic === j && id !== i) { out.push([i, j, id]); break; }
                if (id === j && ic !== i) { out.push([i, j, ic]); break; }
            }
        }
    }
    return out;
}

function _computeMarkerAttachRotation(mol, groupParsed, bind, gind, zX, zY, zGX, zGY) {
    const Xb = mol.atoms[mol.getAtomIndex(bind.xId)].pos;
    const Yb = mol.atoms[mol.getAtomIndex(bind.yId)].pos;
    const Ab = mol.atoms[mol.getAtomIndex(bind.aId)].pos;
    const fg = _getParsedPos(groupParsed.pos, gind[0]).clone().sub(_getParsedPos(groupParsed.pos, gind[2])).normalize();
    const ug = _getParsedPos(groupParsed.pos, gind[1]).clone().sub(_getParsedPos(groupParsed.pos, gind[2])).normalize();
    const fb = Xb.clone().sub(Ab).normalize();
    const ub = Yb.clone().sub(Ab).normalize();
    const Mb = Mat3.fromForwardUp(fb, ub);
    const Mg = Mat3.fromForwardUp(fg, ug);
    return Mat3.mul(Mb, Mg.clone().transpose());
}

function _transformParsed(parsed, R, Xb, A2) {
    const n = parsed.types.length | 0;
    const pos = new Float32Array(n * 3);
    const tmp = new Vec3();
    const tmp2 = new Vec3();
    for (let i = 0; i < n; i++) {
        const i3 = i * 3;
        tmp.set(parsed.pos[i3] - A2.x, parsed.pos[i3 + 1] - A2.y, parsed.pos[i3 + 2] - A2.z);
        R.mulVec(tmp, tmp2);
        tmp2.add(Xb);
        pos[i3] = tmp2.x;
        pos[i3 + 1] = tmp2.y;
        pos[i3 + 2] = tmp2.z;
    }
    return { ...parsed, pos };
}

function _removeAtomsFromParsed(parsed, toRemoveSet) {
    const n = parsed.types.length | 0;
    const oldToNew = new Int32Array(n).fill(-1);
    let nNew = 0;
    for (let i = 0; i < n; i++) {
        if (!toRemoveSet.has(i)) { oldToNew[i] = nNew; nNew++; }
    }
    const pos = new Float32Array(nNew * 3);
    const types = new Uint8Array(nNew);
    for (let i = 0; i < n; i++) {
        const j = oldToNew[i];
        if (j < 0) continue;
        const i3 = i * 3;
        const j3 = j * 3;
        pos[j3] = parsed.pos[i3];
        pos[j3 + 1] = parsed.pos[i3 + 1];
        pos[j3 + 2] = parsed.pos[i3 + 2];
        types[j] = parsed.types[i];
    }
    const bonds = [];
    for (const [a, b] of parsed.bonds) {
        const na = oldToNew[a | 0];
        const nb = oldToNew[b | 0];
        if (na >= 0 && nb >= 0) bonds.push([na, nb]);
    }
    return { pos, types, bonds, lvec: parsed.lvec, oldToNew };
}

/// Distance between two atoms (using pos.dist2).
export function atomDist(a, b) { return Math.sqrt(a.pos.dist2(b.pos)); }

/// Angle in degrees at atom oa between ob and oc.
export function atomAngleDeg(oa, ob, oc) {
    const u = new Vec3().setV(ob.pos).sub(oa.pos);
    const v = new Vec3().setV(oc.pos).sub(oa.pos);
    const nu = u.norm(), nv = v.norm();
    if (!(nu > 1e-12 && nv > 1e-12)) return NaN;
    const c = u.dot(v) / (nu * nv);
    return Math.acos(Math.max(-1, Math.min(1, c))) * (180 / Math.PI);
}

/// Get neighbor atom indices for atom ia (via bond list).
export function neighborIndices(mol, ia) {
    const out = [];
    const a = mol.atoms[ia];
    if (!a) return out;
    for (const ib of a.bonds) {
        const b = mol.bonds[ib | 0];
        if (!b) continue;
        b.ensureIndices(mol);
        const jb = b.other(ia);
        if (jb >= 0) out.push(jb);
    }
    return out;
}

/// Set of bonded pairs as "lo-hi" strings.
export function bondedPairSet(mol) {
    const s = new Set();
    for (const b of mol.bonds) {
        if (!b) continue;
        b.ensureIndices(mol);
        const ia = b.a | 0, ib = b.b | 0;
        if (ia < 0 || ib < 0) continue;
        const lo = Math.min(ia, ib), hi = Math.max(ia, ib);
        s.add(`${lo}-${hi}`);
    }
    return s;
}

/// Install utility helpers onto EditableMolecule (polymer/attach/replicate).
export function installMoleculeUtilsMethods(cls = EditableMolecule) {
    console.log('[installMoleculeUtilsMethods] installing on', cls && cls.name);
    if (!cls || !cls.prototype) throw new Error('installMoleculeUtilsMethods: invalid class');
    cls.assemblePolymerFromTokens = assemblePolymerFromTokens;
    cls.prototype.assemblePolymerFromTokens = function (tokens, monomers, opts = {}) {
        return assemblePolymerFromTokens(tokens, monomers, opts);
    };
    cls.prototype.appendMolecule = function (otherMol, opts = {}) {
        return appendMolecule(this, otherMol, opts);
    };
    cls.prototype.attachGroupByMarker = function (groupParsed, markerX = 'Xe', markerY = 'He', opts = {}) {
        return attachGroupByMarker(this, groupParsed, markerX, markerY, opts);
    };
    cls.prototype.attachMoleculeByMarker = function (otherMol, markerX = 'Xe', markerY = 'He', opts = {}) {
        return attachMoleculeByMarker(this, otherMol, markerX, markerY, opts);
    };
    cls.prototype.attachParsedByDirection = function (capAtom, groupParsed, params = {}) {
        return attachParsedByDirection(this, capAtom, groupParsed, params);
    };
    cls.prototype.attachMoleculeByDirection = function (capAtom, otherMol, params = {}) {
        return attachMoleculeByDirection(this, otherMol, capAtom, params);
    };
    cls.prototype.replicate = function (nrep, lvec = null) {
        return replicateMolecule(this, nrep, lvec);
    };
    // expose helpers (optional, low-level)
    cls._getParsedPos = _getParsedPos;
    cls._findMarkerPairsMol = _findMarkerPairsMol;
    cls._findMarkerPairsParsed = _findMarkerPairsParsed;
    cls._computeMarkerAttachRotation = _computeMarkerAttachRotation;
    cls._transformParsed = _transformParsed;
    cls._removeAtomsFromParsed = _removeAtomsFromParsed;
}
