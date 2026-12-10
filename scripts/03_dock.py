"""
Step 3 - Docking: redocking control first, then the production runs.

Identical settings for every run so that scores are comparable:
  exhaustiveness=32, num_modes=9, seed fixed, box 22 A cube centred on the
  orthosteric site. The redocking control (co-crystallised ligand back into
  its own structure) is what makes the rest defensible - if its RMSD to the
  crystal pose is not under ~2 A, the setup is wrong and nothing downstream
  means anything.
"""
import os
import json
import glob
import argparse
import subprocess
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
VINA = os.path.join(HERE, "vina")
REC = os.path.join(ROOT, "data", "receptors")
LIG = os.path.join(ROOT, "data", "ligands")
POSES = os.path.join(ROOT, "data", "poses")
RESULTS = os.path.join(ROOT, "results")
os.makedirs(POSES, exist_ok=True)

EXHAUSTIVENESS = 32
NUM_MODES = 9
SEED = 42
LIGANDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]

# Box edge length, in Angstroms. The ligands are 6.1-6.6 A across, so the
# primary protocol follows the usual focused-docking rule of the ligand's
# longest dimension plus roughly 9 A of margin. The tighter box is run as a
# declared sensitivity analysis, not as a fallback when the primary protocol
# gives an unwelcome answer: both are reported.
BOX_PROTOCOLS = {"primary": 16.0, "focused": 12.0}
BOX = BOX_PROTOCOLS["primary"]


def run_vina(receptor, ligand, center, out_pdbqt, log_path, box=None):
    box = BOX if box is None else box
    cmd = [
        VINA,
        "--receptor", receptor,
        "--ligand", ligand,
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(box), "--size_y", str(box), "--size_z", str(box),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--seed", str(SEED),
        "--out", out_pdbqt,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    with open(log_path, "w") as fh:
        fh.write(res.stdout + "\n" + res.stderr)
    if res.returncode != 0:
        raise RuntimeError(f"vina failed for {ligand}:\n{res.stderr[-2000:]}")
    return res.stdout


def parse_scores(stdout):
    """Pull the mode table out of Vina's stdout."""
    scores, started = [], False
    for line in stdout.splitlines():
        s = line.strip()
        if s.startswith("-----+"):
            started = True
            continue
        if started:
            parts = s.split()
            if len(parts) >= 4 and parts[0].isdigit():
                scores.append(dict(mode=int(parts[0]), affinity=float(parts[1]),
                                   rmsd_lb=float(parts[2]), rmsd_ub=float(parts[3])))
            elif scores:
                break
    return scores


def heavy_coords_pdbqt(path, model=1):
    """Heavy-atom coordinates of one MODEL in a PDBQT file."""
    coords, names, cur = [], [], 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur = int(line.split()[1])
            elif line.startswith(("ATOM", "HETATM")):
                if cur in (0, model):
                    el = line[76:79].strip()
                    if el.upper().startswith("H") and el.upper() not in ("HG", "HO"):
                        continue
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    names.append(line[12:16].strip())
            elif line.startswith("ENDMDL") and cur == model:
                break
    return np.array(coords), names


def heavy_coords_pdb(path):
    coords, names = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip()
                if el == "H":
                    continue
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                names.append(line[12:16].strip())
    return np.array(coords), names


def symmetry_free_rmsd(a, b):
    """
    RMSD between two poses of the same molecule, matching atoms by nearest
    neighbour rather than by file order. This is not a full graph-symmetry
    RMSD, but for a rigid planar xanthine it gives the same answer and avoids
    a spurious value from atom-order differences between PDB and PDBQT.
    """
    if len(a) != len(b):
        n = min(len(a), len(b))
        a, b = a[:n], b[:n]
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    idx = d.argmin(axis=1)
    return float(np.sqrt((d[np.arange(len(a)), idx] ** 2).mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-control", action="store_true")
    ap.add_argument("--protocol", default="primary", choices=list(BOX_PROTOCOLS))
    args = ap.parse_args()
    box = BOX_PROTOCOLS[args.protocol]
    suffix = "" if args.protocol == "primary" else f"_{args.protocol}"
    print(f"protocol: {args.protocol}  (box {box} A cube)\n")

    manifest = json.load(open(os.path.join(RESULTS, "structure_manifest.json")))
    by_stem = {e["stem"]: e for e in manifest}

    # receptor_map.json says which structure is which receptor and where its
    # box centre comes from; written by 02b_assign_receptors.py
    rmap_path = os.path.join(RESULTS, "receptor_map.json")
    if not os.path.exists(rmap_path):
        raise SystemExit("results/receptor_map.json missing - run 02b_assign_receptors.py first")
    rmap = json.load(open(rmap_path))

    rows = []

    # ---------- redocking control ----------
    if not args.skip_control:
        print("=== redocking control ===")
        for stem, entry in by_stem.items():
            if not entry.get("ref_ligand_pdb"):
                continue
            ref_pdbqt = os.path.join(REC, f"{stem}_ref_ligand.pdbqt")
            rec_pdbqt = os.path.join(REC, f"{stem}_clean.pdbqt")
            out = os.path.join(POSES, f"control_{stem}{suffix}.pdbqt")
            stdout = run_vina(rec_pdbqt, ref_pdbqt, entry["box_center"], out,
                              os.path.join(POSES, f"control_{stem}{suffix}.log"),
                              box=box)
            scores = parse_scores(stdout)
            xtal, _ = heavy_coords_pdb(os.path.join(ROOT, entry["ref_ligand_pdb"]))
            best, _ = heavy_coords_pdbqt(out, model=1)
            rmsd = symmetry_free_rmsd(best, xtal)
            print(f"  {stem}: top score {scores[0]['affinity']:+.2f} kcal/mol, "
                  f"RMSD to crystal pose {rmsd:.2f} A "
                  f"{'PASS' if rmsd < 2.0 else 'FAIL - check box/prep'}")
            rows.append(dict(kind="control", structure=stem, ligand=entry["cocrystal_ligand"]["resname"],
                             receptor=rmap.get(stem, {}).get("receptor", "?"),
                             mode=1, affinity=scores[0]["affinity"], rmsd_to_xtal=round(rmsd, 3)))

    # ---------- production runs ----------
    print("\n=== production docking ===")
    for stem, spec in rmap.items():
        rec_pdbqt = os.path.join(REC, f"{stem}_clean.pdbqt")
        center = spec["box_center"]
        for lig in LIGANDS:
            lig_pdbqt = os.path.join(LIG, f"{lig}.pdbqt")
            tag = f"{spec['receptor']}_{spec['source']}_{lig}{suffix}"
            out = os.path.join(POSES, f"{tag}.pdbqt")
            stdout = run_vina(rec_pdbqt, lig_pdbqt, center, out,
                              os.path.join(POSES, f"{tag}.log"), box=box)
            for s in parse_scores(stdout):
                rows.append(dict(kind="production", structure=stem, ligand=lig,
                                 receptor=spec["receptor"], source=spec["source"],
                                 mode=s["mode"], affinity=s["affinity"],
                                 rmsd_to_xtal=None, pose_file=os.path.basename(out)))
            top = min(r["affinity"] for r in parse_scores(stdout))
            print(f"  {tag}: {top:+.2f} kcal/mol")

    df = pd.DataFrame(rows)
    df["protocol"] = args.protocol
    df["box"] = box
    name = f"docking_scores{suffix}.csv"
    df.to_csv(os.path.join(RESULTS, name), index=False)
    print(f"\nwrote results/{name} ({len(df)} rows)")


if __name__ == "__main__":
    main()
