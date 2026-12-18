import assert from 'assert';
import { EditableMolecule } from '../js/EditableMolecule.js';
import { dedupMolAtomsByTolA } from '../js/CrystalUtils.js';

function makeMolWithDup() {
    const mol = new EditableMolecule();
    const id0 = mol.addAtom(0, 0, 0, 6);
    const id1 = mol.addAtom(0.05, 0, 0, 6); // dup within tol=0.1
    const id2 = mol.addAtom(1, 0, 0, 6);
    return { mol, ids: [id0, id1, id2] };
}

(function test_remove_dup() {
    const { mol, ids } = makeMolWithDup();
    assert.equal(mol.nAtoms, 3);
    const r = dedupMolAtomsByTolA(mol, 0.1, { bPrint: false, bError: false });
    assert.equal(r.nRemoved, 1);
    assert.equal(mol.nAtoms, 2);
    assert.equal(mol.getAtomIndex(ids[1]), -1); // removed
})();

(function test_error_on_dup() {
    const { mol } = makeMolWithDup();
    let thrown = false;
    try {
        dedupMolAtomsByTolA(mol, 0.1, { bPrint: false, bError: true });
    } catch (e) {
        thrown = true;
    }
    assert.ok(thrown);
})();

console.log('OK test_dedupMolAtomsByTolA');
