"""
Step 1 - Ligand preparation.

Builds 3D conformers for the four methylxanthines from canonical SMILES and
writes both SDF and PDBQT. One identical protocol for all four ligands, so
nothing downstream is confounded by preparation differences.

Protonation: all four xanthines are neutral at pH 7.4 (the N7-H of
theophylline has pKa ~8.8, the ring nitrogens are very weakly basic), so no
ionisation step is applied. This is stated explicitly because it is an
assumption a reviewer will check.
"""
import os
import sys
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pdbqt import write_pdbqt  # noqa: E402  - local helper, no OpenBabel needed

OUT = os.path.join(os.path.dirname(__file__), "..", "data", "ligands")
os.makedirs(OUT, exist_ok=True)

# Canonical SMILES. N1/N3/N7 methylation pattern noted for H5.
LIGANDS = {
    "caffeine":     dict(smiles="Cn1c(=O)c2c(ncn2C)n(C)c1=O",  methyls=(1, 3, 7), n7_free=False),
    "theophylline": dict(smiles="Cn1c(=O)c2[nH]cnc2n(C)c1=O",  methyls=(1, 3),    n7_free=True),
    "theobromine":  dict(smiles="Cn1cnc2c1c(=O)[nH]c(=O)n2C",  methyls=(3, 7),    n7_free=False),
    "paraxanthine": dict(smiles="Cn1c(=O)[nH]c2c(ncn2C)c1=O",  methyls=(1, 7),    n7_free=False),
}


def build(name, smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"bad SMILES for {name}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D          # fixed seed -> reproducible conformers
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError(f"embedding failed for {name}")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    sdf = os.path.join(OUT, f"{name}.sdf")
    Chem.MolToMolFile(mol, sdf)

    pdbqt = os.path.join(OUT, f"{name}.pdbqt")
    write_pdbqt(mol, pdbqt, name=name[:3].upper())
    return mol, sdf, pdbqt


rows = []
for name, spec in LIGANDS.items():
    mol, sdf, pdbqt = build(name, spec["smiles"])
    noh = Chem.RemoveHs(mol)
    rows.append(dict(
        ligand=name,
        smiles=spec["smiles"],
        formula=Chem.rdMolDescriptors.CalcMolFormula(noh),
        mw=round(Descriptors.MolWt(noh), 2),
        heavy_atoms=noh.GetNumHeavyAtoms(),
        rotatable_bonds=Descriptors.NumRotatableBonds(noh),
        hbd=Descriptors.NumHDonors(noh),
        hba=Descriptors.NumHAcceptors(noh),
        methyl_positions="/".join(str(m) for m in spec["methyls"]),
        n7_free=spec["n7_free"],
        sdf=os.path.relpath(sdf),
        pdbqt=os.path.relpath(pdbqt),
    ))

df = pd.DataFrame(rows)
res = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(res, exist_ok=True)
df.to_csv(os.path.join(res, "ligand_properties.csv"), index=False)
print(df.drop(columns=["sdf", "pdbqt", "smiles"]).to_string(index=False))
