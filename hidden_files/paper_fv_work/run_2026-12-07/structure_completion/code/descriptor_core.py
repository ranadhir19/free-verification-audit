"""Descriptor computation copied verbatim from rebuild/code/descriptors.py
(the per-molecule RDKit block), factored into a function so the K2 check
and the Panel-2 descriptor build run the IDENTICAL logic. Do not edit the
computation; if it diverges from descriptors.py the K2 check is void.
"""
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors


def compute_row(mid, smi):
    """Returns (row_dict or None, ok_bool) exactly as descriptors.py does."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, False
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    row = {
        "mol_id": mid, "MolWt": mw, "MolLogP": logp,
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "NumHDonors": hbd, "NumHAcceptors": hba,
        "NumRotatableBonds": Lipinski.NumRotatableBonds(mol),
        "RingCount": rdMolDescriptors.CalcNumRings(mol),
        "NumAromaticRings": Lipinski.NumAromaticRings(mol),
        "FractionCSP3": Lipinski.FractionCSP3(mol),
        "HeavyAtomCount": mol.GetNumHeavyAtoms(),
        "QED": QED.qed(mol), "LipinskiViolations": viol,
    }
    return row, True
