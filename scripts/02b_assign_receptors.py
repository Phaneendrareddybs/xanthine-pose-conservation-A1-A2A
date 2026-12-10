"""
Step 2b - Decide which structure is A1 and which is A2A, and give every
structure a docking-box centre.

Assignment is made from the structure itself (sequence signature at the two
positions that differ between the receptors, plus the file title), never from
the filename, so a mislabelled download is caught rather than propagated.

AlphaFold models carry no ligand, so their box centre is transferred from the
matching experimental structure by superposing CA atoms on shared residue
numbers (Kabsch) and mapping the centre through that transform.
"""
import os
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
RESULTS = os.path.join(ROOT, "results")
REC = os.path.join(ROOT, "data", "receptors")

# The 7.35 position is the selectivity filter: Thr270 in A1, Met270 in A2A.
# Used here only as a sequence fingerprint to tell the two receptors apart.
SIGNATURE = {"A1": (270, "THR"), "A2A": (270, "MET")}


def ca_by_resseq(pdb_path):
    out = {}
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                out[int(line[22:26])] = (
                    line[17:20].strip(),
                    np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                )
    return out


def classify(entry):
    ca = ca_by_resseq(os.path.join(ROOT, entry["clean_pdb"]))
    title = (entry.get("title") or "").upper()
    votes = []
    for rec, (num, name) in SIGNATURE.items():
        if num in ca and ca[num][0] == name:
            votes.append((rec, f"residue {num} is {name}"))
    if len(votes) == 1:
        return votes[0][0], votes[0][1]
    # fall back to the title
    if "A2A" in title or "A(2A)" in title or "ADORA2A" in title:
        return "A2A", "title mentions A2A"
    if "A1 " in title or "A(1)" in title or "ADORA1" in title:
        return "A1", "title mentions A1"
    return None, "could not classify - check this structure by hand"


def kabsch(P, Q):
    """Rotation+translation mapping P onto Q."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    rmsd = float(np.sqrt((((P - pc) @ R.T - (Q - qc)) ** 2).sum(axis=1).mean()))
    return R, pc, qc, rmsd


def main():
    manifest = json.load(open(os.path.join(RESULTS, "structure_manifest.json")))
    for e in manifest:
        e["receptor"], e["assignment_reason"] = classify(e)
        e["is_model"] = e["cocrystal_ligand"] is None
        print(f"{e['stem']:<28} -> {str(e['receptor']):<5} ({e['assignment_reason']})")

    unresolved = [e for e in manifest if e["receptor"] is None]
    if unresolved:
        raise SystemExit("\nStop: unclassified structures above. "
                         "Open them and check before going further.")

    rmap = {}
    experimental = [e for e in manifest if not e["is_model"]]
    for e in manifest:
        if not e["is_model"]:
            rmap[e["stem"]] = dict(receptor=e["receptor"], source="xray",
                                   box_center=e["box_center"],
                                   box_center_origin="co-crystallised ligand centroid")
            continue
        # model: borrow the centre from the matching experimental structure
        ref = next((x for x in experimental if x["receptor"] == e["receptor"]), None)
        if ref is None:
            raise SystemExit(f"No experimental {e['receptor']} structure to place "
                             f"the box for {e['stem']}. Upload one.")
        mca = ca_by_resseq(os.path.join(ROOT, e["clean_pdb"]))
        rca = ca_by_resseq(os.path.join(ROOT, ref["clean_pdb"]))
        shared = sorted(set(mca) & set(rca))
        shared = [n for n in shared if mca[n][0] == rca[n][0]]
        if len(shared) < 50:
            raise SystemExit(f"Only {len(shared)} matching residues between "
                             f"{e['stem']} and {ref['stem']} - numbering differs, "
                             f"align by hand.")
        P = np.array([mca[n][1] for n in shared])
        Q = np.array([rca[n][1] for n in shared])
        R, pc, qc, rmsd = kabsch(P, Q)
        # inverse-map the reference box centre into the model's frame
        centre_model = (np.array(ref["box_center"]) - qc) @ R + pc
        rmap[e["stem"]] = dict(
            receptor=e["receptor"], source="alphafold",
            box_center=[round(float(v), 3) for v in centre_model],
            box_center_origin=f"transferred from {ref['stem']} "
                              f"({len(shared)} CA, backbone RMSD {rmsd:.2f} A)",
            superposition_rmsd=round(rmsd, 3),
            n_aligned=len(shared),
        )
        print(f"  {e['stem']}: box centre transferred from {ref['stem']}, "
              f"CA RMSD {rmsd:.2f} A over {len(shared)} residues")

    with open(os.path.join(RESULTS, "receptor_map.json"), "w") as fh:
        json.dump(rmap, fh, indent=2)
    with open(os.path.join(RESULTS, "structure_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=2)
    print("\nwrote results/receptor_map.json")


if __name__ == "__main__":
    main()
