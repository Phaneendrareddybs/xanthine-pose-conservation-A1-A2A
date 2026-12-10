"""
Minimal PDBQT writer for rigid ligands, so the pipeline needs no OpenBabel
command-line tool (which is awkward to install on Windows).

This is valid only because all four methylxanthines are rigid: the fused
bicyclic core is planar and the methyl groups are not rotatable bonds in
AutoDock's sense, so every ligand is a single ROOT with TORSDOF 0. The
writer refuses to run on anything with rotatable bonds rather than silently
producing a file that treats a flexible ligand as rigid.

AutoDock atom types assigned:
    C   aliphatic carbon          A   aromatic carbon
    N   nitrogen, no H to donate  NA  nitrogen, H-bond acceptor
    OA  oxygen, H-bond acceptor   HD  hydrogen on N or O (polar, donor)
Non-polar hydrogens are merged into their parent heavy atom, which is what
Vina's default scoring function expects.
"""
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors


def _atom_type(atom):
    sym = atom.GetSymbol()
    if sym == "C":
        return "A" if atom.GetIsAromatic() else "C"
    if sym == "N":
        # A ring N carrying no hydrogen can accept; one with an H donates.
        if atom.GetTotalNumHs() > 0:
            return "N"
        return "NA" if atom.GetIsAromatic() or atom.GetDegree() < 3 else "N"
    if sym == "O":
        return "OA"
    if sym == "S":
        return "SA"
    if sym == "H":
        nbr = atom.GetNeighbors()[0]
        return "HD" if nbr.GetSymbol() in ("N", "O", "S") else "H"
    return sym.upper()


def mol_to_pdbqt(mol, name="LIG", check_rigid=True):
    """Return PDBQT text for a 3D, hydrogen-bearing, Gasteiger-charged mol."""
    if mol.GetNumConformers() == 0:
        raise ValueError("molecule has no 3D conformer")
    n_rot = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))
    if check_rigid and n_rot > 0:
        raise ValueError(
            f"{name} has {n_rot} rotatable bond(s); this writer only handles "
            f"rigid ligands. Use Meeko or OpenBabel for flexible ones."
        )

    AllChem.ComputeGasteigerCharges(mol)
    conf = mol.GetConformer()

    # Merge non-polar hydrogens: fold their charge into the parent carbon and
    # drop them from the output, as AutoDock expects.
    charges, keep = {}, []
    for atom in mol.GetAtoms():
        q = float(atom.GetDoubleProp("_GasteigerCharge"))
        if q != q:  # NaN guard
            q = 0.0
        charges[atom.GetIdx()] = q
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "H":
            nbr = atom.GetNeighbors()[0]
            if nbr.GetSymbol() not in ("N", "O", "S"):
                charges[nbr.GetIdx()] += charges[atom.GetIdx()]
                continue
        keep.append(atom.GetIdx())

    lines = [f"REMARK  rigid ligand written by pdbqt.py  ({name})",
             f"REMARK  {len(keep)} atoms, TORSDOF 0", "ROOT"]
    counts = {}
    for serial, idx in enumerate(keep, start=1):
        atom = mol.GetAtomWithIdx(idx)
        p = conf.GetAtomPosition(idx)
        sym = atom.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        aname = f"{sym}{counts[sym]}"[:4]
        t = _atom_type(atom)
        # Strict PDB column layout. Getting this wrong by even one character
        # makes Vina reject the file with a coordinate parsing error, so the
        # fields are laid out explicitly against the spec:
        #   1-6 record, 7-11 serial, 13-16 name, 17 altLoc, 18-20 resName,
        #   22 chain, 23-26 resSeq, 27 iCode, 31-38 x, 39-46 y, 47-54 z,
        #   55-60 occupancy, 61-66 bFactor, then charge and AutoDock type.
        lines.append(
            "ATOM  "                      # cols 1-6
            f"{serial:>5}"                # 7-11
            " "                           # 12
            f"{aname:<4}"                 # 13-16
            " "                           # 17  altLoc
            f"{name:>3}"                  # 18-20
            " "                           # 21
            "A"                           # 22  chain
            f"{1:>4}"                     # 23-26 resSeq
            " "                           # 27  iCode
            "   "                         # 28-30
            f"{p.x:>8.3f}{p.y:>8.3f}{p.z:>8.3f}"   # 31-54
            f"{1.00:>6.2f}{0.00:>6.2f}"            # 55-66
            f"{charges[idx]:>10.3f} {t:<2}"
        )
    lines += ["ENDROOT", "TORSDOF 0"]
    return "\n".join(lines) + "\n"


def write_pdbqt(mol, path, name="LIG", check_rigid=True):
    with open(path, "w") as fh:
        fh.write(mol_to_pdbqt(mol, name=name, check_rigid=check_rigid))
    return path
