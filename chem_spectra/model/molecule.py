from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw, rdDepictor   # noqa: F401

from chem_spectra.lib.shared.buffer import store_str_in_tmp
import chem_spectra.lib.chem.ifg as ifg


class UnreadableMolfile(ValueError):
    """RDKit could not build a molecule from the molfile it was given."""


class MoleculeModel:
    def __init__(self, molfile, layout=False, decorate=False):
        is_molfile_str = type(molfile).__name__ == 'str'
        self.moltxt = molfile if is_molfile_str else molfile.core
        self.layout = layout
        self.decorate = decorate
        self.mol = self._set_mol()
        self.smi = self._set_smi()
        self.mass = self._set_mass()
        self.svg = self._set_svg()

    def _decorate(self, mol):
        if self.layout == '1H':
            # a molecule RDKit reads can still fail here; that is the same
            # unreadable molfile for the caller, not a 500
            try:
                m_hyd = Chem.AddHs(mol)
                AllChem.Compute2DCoords(m_hyd)
                self.moltxt = Chem.MolToMolBlock(m_hyd)
            except (RuntimeError, ValueError) as err:
                raise UnreadableMolfile(f'RDKit could not decorate the molecule: {err}') from err
            return m_hyd
        else:
            return mol

    def _set_mol(self):
        if not self.moltxt:
            return False
        tf = store_str_in_tmp(self.moltxt, suffix='.mol')
        mol = Chem.MolFromMolFile(tf.name)
        tf.close()
        if mol is None:
            # RDKit returns None rather than raising; without this the
            # failure surfaced later as a TypeError from MolToSmiles.
            raise UnreadableMolfile('RDKit could not read the molfile')

        if self.decorate:
            mol = self._decorate(mol)
        return mol

    def _set_smi(self):
        smi = Chem.MolToSmiles(self.mol, canonical=True)
        return smi

    def _set_mass(self):
        mass = Descriptors.ExactMolWt(self.mol)
        return mass

    def _set_svg(self):
        drawer = Draw.MolDraw2DSVG(300, 150)
        try:
            drawer.DrawMolecule(self.mol)
            drawer.FinishDrawing()
        except (RuntimeError, ValueError) as err:
            raise UnreadableMolfile(f'RDKit could not draw the molecule: {err}') from err
        svg = drawer.GetDrawingText().replace('svg:', '')
        return svg

    def _clear_mapnum(self, mol):
        [
            atom.ClearProp('molAtomMapNumber')
            for atom in mol.GetAtoms()
            if atom.HasProp('molAtomMapNumber')
        ]

    def fgs(self):
        fg_smas = []
        fgs = ifg.identify_functional_groups(self.mol)

        for fg in fgs:
            target = fg.type
            mol = Chem.MolFromSmarts(target)
            self._clear_mapnum(mol)
            sma = Chem.MolToSmarts(mol)
            fg_smas.append(sma)

        return list(set(fg_smas))
