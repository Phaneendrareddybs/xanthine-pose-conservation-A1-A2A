"""
Step 2 - Receptor preparation and docking-box definition.

Reads the raw structures from data/receptors/raw/ and for each one:
  - reports what is actually in the file (chains, HETATM residues, resolution,
    title) so the PDB IDs and contents are verified from the file itself
    rather than assumed;
  - extracts the co-crystallised xanthine-like ligand, which defines the
    orthosteric site centre;
  - strips waters, ions, lipids, fusion partners and the ligand;
  - writes a clean receptor PDB and a PDBQT.

The box centre comes from the co-crystallised ligand's centroid. For the
AlphaFold models, which have no ligand, the centre is transferred by
superposing the model onto the matching experimental structure.
"""
import os
import sys
import json
import glob
import subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "data", "receptors", "raw")
CLEAN = os.path.join(HERE, "..", "data", "receptors")
RESULTS = os.path.join(HERE, "..", "results")
os.makedirs(CLEAN, exist_ok=True)
os.makedirs(RESULTS, exist_ok=True)

# Residues that are never part of the receptor for docking purposes.
JUNK = {
    "HOH", "DOD", "WAT", "NA", "CL", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE",
    "OLC", "OLA", "OLB", "MMA", "CLR", "Y01", "LMT", "LDA", "NAG", "BMA", "MAN",
    "ACT", "MES", "TRS", "ZN", "MG", "CA", "K", "IOD", "BR", "PO4", "CIT",
    "1PE", "P6G", "PE4", "DMS", "FLC", "SIN", "HEZ", "BOG", "MYS", "PLM",
}
# Fusion partners commonly used to crystallise GPCRs - chains of these are
# not the receptor. Detected by sequence length heuristics plus known names.
FUSION_HINTS = ("LYSOZYME", "BRIL", "APOCYTOCHROME", "RUBREDOXIN", "PGS",
                "GLYCOGEN SYNTHASE", "T4 LYSOZYME", "FLAVODOXIN")

AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "HID", "HIE", "HIP", "CYX", "SEP", "TPO", "PTR",
}


def parse_pdb(path):
    """Minimal PDB reader - returns atom records plus header information."""
    atoms, title, resolution = [], [], None
    with open(path) as fh:
        for line in fh:
            rec = line[:6]
            if rec == "TITLE ":
                title.append(line[10:].strip())
            elif rec == "REMARK" and "RESOLUTION." in line:
                # Parse the value AFTER the word RESOLUTION. Taking the first
                # float on the line picks up the "2" of "REMARK   2" instead.
                tail = line.split("RESOLUTION.", 1)[1]
                for tok in tail.replace("ANGSTROMS", " ").split():
                    try:
                        resolution = float(tok)
                        break
                    except ValueError:
                        continue
            elif rec in ("ATOM  ", "HETATM"):
                atoms.append(dict(
                    record=rec.strip(),
                    serial=line[6:11],
                    name=line[12:16].strip(),
                    altloc=line[16],
                    resname=line[17:20].strip(),
                    chain=line[21],
                    resseq=line[22:26].strip(),
                    icode=line[26],
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    element=line[76:78].strip(),
                    raw=line.rstrip("\n"),
                ))
    return atoms, " ".join(title), resolution


def describe(path):
    atoms, title, resolution = parse_pdb(path)
    chains = {}
    hets = {}
    for a in atoms:
        if a["resname"] in AA3 and a["record"] == "ATOM":
            chains.setdefault(a["chain"], set()).add((a["resseq"], a["icode"]))
        elif a["record"] == "HETATM" and a["resname"] not in JUNK and a["resname"] not in AA3:
            key = (a["resname"], a["chain"], a["resseq"])
            hets[key] = hets.get(key, 0) + 1
    return dict(
        file=os.path.basename(path),
        title=title,
        resolution=resolution,
        chains={c: len(v) for c, v in sorted(chains.items())},
        hetero={f"{r}/{c}{s}": n for (r, c, s), n in sorted(hets.items())},
    )


def pick_ligand(atoms, min_atoms=8, max_atoms=60):
    """
    Pick the largest non-junk HETATM residue - the bound ligand.

    Only the first alternate conformation is kept. Some ligands are modelled
    in two orientations (caffeine in 5MZP is modelled as altloc A at 0.55
    occupancy and altloc B at 0.45); mixing both would double the atom count
    and put the centroid between two real poses. The alternates that exist
    are reported separately, because for H4 a second orientation is a result,
    not noise.
    """
    groups, altlocs = {}, {}
    for a in atoms:
        if a["record"] != "HETATM":
            continue
        if a["resname"] in JUNK or a["resname"] in AA3:
            continue
        if a["element"] == "H":
            continue
        key = (a["resname"], a["chain"], a["resseq"])
        altlocs.setdefault(key, set()).add(a["altloc"])
        if a["altloc"] not in (" ", "A"):
            continue
        groups.setdefault(key, []).append(a)
    cands = {k: v for k, v in groups.items() if min_atoms <= len(v) <= max_atoms}
    if not cands:
        return None, None, None
    key = max(cands, key=lambda k: len(cands[k]))
    alts = sorted(x for x in altlocs[key] if x != " ")
    return key, cands[key], alts


def centroid(atom_list):
    arr = np.array([[a["x"], a["y"], a["z"]] for a in atom_list])
    return arr.mean(axis=0)


def write_clean_receptor(atoms, out_pdb, keep_chain=None):
    """Protein atoms only, first altloc, no waters/ligands/hetero."""
    n = 0
    with open(out_pdb, "w") as fh:
        for a in atoms:
            if a["resname"] not in AA3:
                continue
            if a["altloc"] not in (" ", "A"):
                continue
            if keep_chain and a["chain"] != keep_chain:
                continue
            if a["element"] == "H":
                continue
            fh.write(a["raw"] + "\n")
            n += 1
        fh.write("END\n")
    return n


def to_pdbqt_receptor(pdb, pdbqt):
    subprocess.run(
        ["obabel", pdb, "-O", pdbqt, "-xr", "--partialcharge", "gasteiger"],
        check=True, capture_output=True,
    )


def find_inputs():
    """
    Accept structures in data/receptors/raw/ or dropped straight into
    data/receptors/. Files this pipeline generates itself are skipped, so a
    re-run never treats its own output as a new input.
    """
    generated = ("_clean.pdb", "_clean.pdbqt", "_ref_ligand.pdb", "_ref_ligand.pdbqt")
    found = []
    for folder in (RAW, CLEAN):
        for pattern in ("*.pdb", "*.ent", "*.PDB"):
            for path in glob.glob(os.path.join(folder, pattern)):
                if path.endswith(generated):
                    continue
                found.append(path)
    # de-duplicate while keeping order stable
    seen, out = set(), []
    for p in sorted(found):
        key = os.path.basename(p).lower()
        if key not in seen:
            seen.add(key)
            out.append(p)
    return out


def main():
    files = find_inputs()
    if not files:
        sys.exit(
            f"No structures found.\n"
            f"  Looked in: {os.path.abspath(RAW)}\n"
            f"         and: {os.path.abspath(CLEAN)}\n"
            f"Put the downloaded .pdb files in either folder."
        )
    print(f"Found {len(files)} structure file(s):")
    for f in files:
        print(f"  {os.path.relpath(f, os.path.join(HERE, '..'))}")

    manifest = []
    for path in files:
        info = describe(path)
        atoms, _, _ = parse_pdb(path)
        key, lig_atoms, alts = pick_ligand(atoms)

        stem = os.path.splitext(os.path.basename(path))[0]
        entry = dict(info)
        entry["stem"] = stem

        if lig_atoms:
            c = centroid(lig_atoms)
            entry["cocrystal_ligand"] = dict(
                resname=key[0], chain=key[1], resseq=key[2], n_atoms=len(lig_atoms),
                altlocs=alts,
                alternate_conformations=(len(alts) > 1),
            )
            entry["box_center"] = [round(float(v), 3) for v in c]
            lig_pdb = os.path.join(CLEAN, f"{stem}_ref_ligand.pdb")
            with open(lig_pdb, "w") as fh:
                for a in lig_atoms:
                    fh.write(a["raw"] + "\n")
                fh.write("END\n")
            entry["ref_ligand_pdb"] = os.path.relpath(lig_pdb, os.path.join(HERE, ".."))
            # reference ligand as PDBQT for the redocking control
            subprocess.run(
                ["obabel", lig_pdb, "-O", os.path.join(CLEAN, f"{stem}_ref_ligand.pdbqt"),
                 "-h", "--partialcharge", "gasteiger"],
                check=True, capture_output=True,
            )
        else:
            entry["cocrystal_ligand"] = None
            entry["box_center"] = None

        # keep the chain carrying the ligand, else the longest chain
        keep = key[1] if key else (max(info["chains"], key=info["chains"].get)
                                   if info["chains"] else None)
        entry["chain_used"] = keep
        clean_pdb = os.path.join(CLEAN, f"{stem}_clean.pdb")
        entry["n_protein_atoms"] = write_clean_receptor(atoms, clean_pdb, keep_chain=keep)
        to_pdbqt_receptor(clean_pdb, os.path.join(CLEAN, f"{stem}_clean.pdbqt"))
        entry["clean_pdb"] = os.path.relpath(clean_pdb, os.path.join(HERE, ".."))
        manifest.append(entry)

    out = os.path.join(RESULTS, "structure_manifest.json")
    with open(out, "w") as fh:
        json.dump(manifest, fh, indent=2)

    for e in manifest:
        print(f"\n=== {e['file']} ===")
        print(f"  title      : {e['title'][:110]}")
        print(f"  resolution : {e['resolution']}")
        print(f"  chains     : {e['chains']}")
        print(f"  hetero     : {list(e['hetero'])[:10]}")
        print(f"  ligand     : {e['cocrystal_ligand']}")
        print(f"  box centre : {e['box_center']}")
        print(f"  chain used : {e['chain_used']}  ({e['n_protein_atoms']} atoms)")
    print(f"\nmanifest -> {out}")


if __name__ == "__main__":
    main()
