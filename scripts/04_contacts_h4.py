"""
Step 4 - H4: is the binding pose conserved across all four xanthines?

For the top pose of every ligand-receptor pair, measures the three contacts
that define the conserved xanthine pose:

  1. H-bond to the asparagine at 6.55  (N254 in A1, N253 in A2A)
     - heavy-atom donor/acceptor distances from the ligand's ring N and
       carbonyl O to the Asn side-chain ND2 and OD1.
  2. pi-stacking with the ECL2 phenylalanine at 45.52 (F171 in A1, F168 in A2A)
     - ring-centroid separation and the angle between ring planes.
  3. the hydrophobic contact to L250 (A1) / L249 (A2A) on the other face.

Residue numbers are NOT hard-coded blindly: they are resolved against the
actual sequence in each structure and the script reports what it matched, so
a numbering mismatch shows up as an error instead of a wrong measurement.
"""
import os
import json
import argparse
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
RESULTS = os.path.join(ROOT, "results")
POSES = os.path.join(ROOT, "data", "poses")
REC = os.path.join(ROOT, "data", "receptors")

# Geometric criteria (standard, conservative values)
HBOND_MAX = 3.5        # heavy-atom donor-acceptor distance, A
PISTACK_MAX = 5.0      # centroid-centroid, A
PISTACK_ANGLE = 30.0   # deg from parallel
HYDROPHOBIC_MAX = 4.5  # closest heavy-atom approach, A

# Key residues per receptor: (residue number, expected residue name, label)
KEY_RESIDUES = {
    "A1":  dict(asn655=(254, "ASN", "N254 (6.55)"),
                phe4552=(171, "PHE", "F171 (45.52)"),
                leu=(250, "LEU", "L250")),
    "A2A": dict(asn655=(253, "ASN", "N253 (6.55)"),
                phe4552=(168, "PHE", "F168 (45.52)"),
                leu=(249, "LEU", "L249")),
}


def read_pdb_atoms(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip()
                if el == "H":
                    continue
                out.append(dict(
                    name=line[12:16].strip(), resname=line[17:20].strip(),
                    chain=line[21], resseq=int(line[22:26]),
                    xyz=np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                    element=el,
                ))
    return out


# PDBQT files store AutoDock atom types, not elements: aromatic carbon is
# "A", an H-bond-accepting nitrogen is "NA", an accepting oxygen is "OA", a
# polar hydrogen is "HD". Treating these strings as element symbols silently
# excludes most of a xanthine's polar atoms from any element test - which
# looks like a missing hydrogen bond rather than a bug.
AUTODOCK_TO_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O", "OA": "O",
    "OS": "O", "S": "S", "SA": "S", "H": "H", "HD": "H", "HS": "H",
    "F": "F", "CL": "CL", "BR": "BR", "I": "I", "P": "P", "MG": "MG",
    "ZN": "ZN", "CA": "CA", "FE": "FE", "MN": "MN",
}


def autodock_element(tok):
    t = tok.strip().upper()
    if t in AUTODOCK_TO_ELEMENT:
        return AUTODOCK_TO_ELEMENT[t]
    # fall back to the leading alphabetic run, e.g. "C1" -> "C"
    lead = "".join(c for c in t if c.isalpha())
    return AUTODOCK_TO_ELEMENT.get(lead[:1], lead[:1])


def read_pose(path, model=1):
    """
    Heavy atoms of one pose, each tagged with its AutoDock type and whether
    it carries a polar hydrogen.

    The polar hydrogens matter. A hydrogen bond needs a donor and an
    acceptor; two acceptors at 3.2 Angstrom are not bonded to each other,
    they are simply close. PDBQT keeps polar hydrogens as type HD, so a
    nitrogen with an HD attached is a donor and everything else is not.
    """
    heavy, hyd, cur = [], [], 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur = int(line.split()[1])
            elif line.startswith(("ATOM", "HETATM")) and cur in (0, model):
                tok = line[76:79].strip().upper()
                el = autodock_element(tok)
                xyz = np.array([float(line[30:38]), float(line[38:46]),
                                float(line[46:54])])
                if el == "H":
                    if tok == "HD":
                        hyd.append(xyz)
                    continue
                heavy.append(dict(name=line[12:16].strip(), xyz=xyz,
                                  element=el, adtype=tok, donor=False))
            elif line.startswith("ENDMDL") and cur == model:
                break
    if not heavy:
        raise ValueError(f"no heavy atoms read from {path}")
    for h in hyd:
        near = min(heavy, key=lambda a: np.linalg.norm(a["xyz"] - h))
        if np.linalg.norm(near["xyz"] - h) <= 1.25:
            near["donor"] = True
    return heavy


def get_residue(atoms, resseq, expect_name):
    res = [a for a in atoms if a["resseq"] == resseq]
    if not res:
        return None, f"residue {resseq} absent from structure"
    found = res[0]["resname"]
    if found != expect_name:
        return None, f"residue {resseq} is {found}, expected {expect_name} - numbering mismatch"
    return res, None


def ring_plane(coords):
    """Best-fit plane normal through a set of ring atoms."""
    c = coords.mean(axis=0)
    u, s, vt = np.linalg.svd(coords - c)
    return c, vt[2]


def xanthine_rings(pose):
    """
    Pick out the fused bicyclic core, dropping exocyclic methyls and carbonyl
    oxygens, so the ring plane is fitted through ring atoms only. Elements
    here are already normalised from AutoDock types by read_pose.
    """
    core = [a for a in pose if a["element"] in ("N", "C", "O")]
    # carbonyl O and methyl C are terminal: fewer than 2 heavy neighbours < 1.75 A
    xyz = np.array([a["xyz"] for a in core])
    d = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2)
    nbrs = ((d < 1.75) & (d > 0.1)).sum(axis=1)
    ring = [core[i] for i in range(len(core)) if nbrs[i] >= 2]
    return ring, np.array([a["xyz"] for a in ring])


def measure(pose, rec_atoms, receptor):
    keys = KEY_RESIDUES[receptor]
    out, notes = {}, []

    # --- 1. H-bond to Asn 6.55 ---
    asn, err = get_residue(rec_atoms, *keys["asn655"][:2])
    if err:
        notes.append(f"Asn6.55: {err}")
        out["hbond_min_dist"] = None
        out["hbond_count"] = None
    else:
        # Asn side chain: ND2 is the amide NH2 (a donor), OD1 the carbonyl
        # oxygen (an acceptor). Only donor-acceptor pairs can hydrogen bond.
        donors_asn = [a for a in asn if a["name"] == "ND2"]
        acceptors_asn = [a for a in asn if a["name"] == "OD1"]
        donors_lig = [a for a in pose if a.get("donor")]
        acceptors_lig = [a for a in pose
                         if a["element"] == "O"
                         or (a["element"] == "N" and a.get("adtype") == "NA")]

        pairs = ([(np.linalg.norm(d["xyz"] - a["xyz"]), d["name"], a["name"])
                  for d in donors_asn for a in acceptors_lig]
                 + [(np.linalg.norm(a["xyz"] - d["xyz"]), a["name"], d["name"])
                    for a in acceptors_asn for d in donors_lig])
        close = [p for p in pairs if p[0] <= HBOND_MAX]
        out["hbond_min_dist"] = round(min(p[0] for p in pairs), 2) if pairs else None
        out["hbond_count"] = len(close)
        out["hbond_pairs"] = "; ".join(f"{a}-{b} {d:.2f}"
                                       for d, a, b in sorted(close)[:3])
        out["ligand_has_donor"] = bool(donors_lig)
        # Every N/O pair within the cutoff, donor-acceptor or not. Reported
        # so the stricter count can be compared with the looser one that an
        # all-polar-atoms rule would give.
        allpolar = [np.linalg.norm(p["xyz"] - q["xyz"])
                    for p in asn if p["name"] in ("ND2", "OD1")
                    for q in pose if q["element"] in ("N", "O")]
        out["polar_contacts_any"] = sum(1 for d in allpolar if d <= HBOND_MAX)

    # --- 2. pi-stacking with Phe 45.52 ---
    phe, err = get_residue(rec_atoms, *keys["phe4552"][:2])
    if err:
        notes.append(f"Phe45.52: {err}")
        out["pistack_dist"] = out["pistack_angle"] = None
    else:
        ring_names = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
        phe_ring = np.array([a["xyz"] for a in phe if a["name"] in ring_names])
        if len(phe_ring) < 6:
            notes.append("Phe45.52 side chain incomplete")
            out["pistack_dist"] = out["pistack_angle"] = None
        else:
            pc, pn = ring_plane(phe_ring)
            _, lring = xanthine_rings(pose)
            lc, ln = ring_plane(lring)
            ang = np.degrees(np.arccos(abs(np.dot(pn, ln))))
            out["pistack_dist"] = round(float(np.linalg.norm(pc - lc)), 2)
            out["pistack_angle"] = round(float(ang), 1)

    # --- 3. hydrophobic contact to Leu ---
    leu, err = get_residue(rec_atoms, *keys["leu"][:2])
    if err:
        notes.append(f"Leu: {err}")
        out["leu_min_dist"] = None
    else:
        lig_xyz = np.array([a["xyz"] for a in pose])
        leu_xyz = np.array([a["xyz"] for a in leu])
        out["leu_min_dist"] = round(float(
            np.linalg.norm(lig_xyz[:, None] - leu_xyz[None, :], axis=2).min()), 2)

    # --- verdict ---
    ok = (
        out.get("hbond_count") not in (None, 0)
        and out.get("pistack_dist") is not None and out["pistack_dist"] <= PISTACK_MAX
        and out.get("pistack_angle") is not None and out["pistack_angle"] <= PISTACK_ANGLE
        and out.get("leu_min_dist") is not None and out["leu_min_dist"] <= HYDROPHOBIC_MAX
    )
    out["conserved_pose"] = bool(ok)
    out["notes"] = "; ".join(notes)
    return out


SITE_RADIUS = 7.0   # ligand centroid must be this close to the pocket centre


def site_centre(rec_atoms, receptor):
    """
    Midpoint of the sandwich that defines the orthosteric xanthine site: the
    Phe 45.52 ring centroid and the Asn 6.55 side-chain amide.
    """
    keys = KEY_RESIDUES[receptor]
    phe = [a for a in rec_atoms if a["resseq"] == keys["phe4552"][0]
           and a["name"] in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")]
    asn = [a for a in rec_atoms if a["resseq"] == keys["asn655"][0]
           and a["name"] in ("ND2", "OD1", "CG")]
    if not phe or not asn:
        return None
    pc = np.mean([a["xyz"] for a in phe], axis=0)
    ac = np.mean([a["xyz"] for a in asn], axis=0)
    return (pc + ac) / 2.0


def count_models(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                n += 1
    return max(n, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protocol", default="primary",
                    choices=["primary", "focused"],
                    help="which docking protocol's poses to analyse")
    args = ap.parse_args()
    suffix = "" if args.protocol == "primary" else f"_{args.protocol}"
    print(f"analysing protocol: {args.protocol}\n")
    scores = pd.read_csv(os.path.join(RESULTS, f"docking_scores{suffix}.csv"))
    prod = scores[scores["kind"] == "production"].copy()

    rows = []
    for (structure, ligand), grp in prod.groupby(["structure", "ligand"]):
        grp = grp.sort_values("mode")
        pose_file = grp["pose_file"].iloc[0]
        receptor = grp["receptor"].iloc[0]
        source = grp["source"].iloc[0]
        path = os.path.join(POSES, pose_file)
        rec_atoms = read_pdb_atoms(os.path.join(REC, f"{structure}_clean.pdb"))
        centre = site_centre(rec_atoms, receptor)

        # Score every returned mode, then take the best-scoring one that
        # actually sits in the orthosteric site. Vina's global minimum can
        # land in a neighbouring surface pocket by a margin far smaller than
        # the scoring function's own error, so reporting the global minimum
        # without checking where it is measures the wrong cavity.
        best_on_site, global_best = None, None
        for _, mr in grp.iterrows():
            mode = int(mr["mode"])
            try:
                pose = read_pose(path, model=mode)
            except ValueError:
                continue
            cen = np.mean([a["xyz"] for a in pose], axis=0)
            dist = float(np.linalg.norm(cen - centre)) if centre is not None else np.nan
            entry = (float(mr["affinity"]), mode, pose, dist)
            if global_best is None:
                global_best = entry
            if dist <= SITE_RADIUS and best_on_site is None:
                best_on_site = entry

        chosen = best_on_site or global_best
        affinity, mode, pose, dist = chosen
        meas = measure(pose, rec_atoms, receptor)
        rows.append(dict(
            receptor=receptor, source=source, ligand=ligand,
            affinity=affinity, mode_used=mode,
            centroid_to_site=round(dist, 2),
            in_orthosteric_site=bool(best_on_site is not None),
            global_best_affinity=global_best[0],
            global_best_mode=global_best[1],
            global_best_on_site=bool(global_best[3] <= SITE_RADIUS),
            n_modes=count_models(path),
            **meas))

    df = pd.DataFrame(rows).sort_values(["receptor", "source", "ligand"])
    df["protocol"] = args.protocol
    df.to_csv(os.path.join(RESULTS, f"h4_contacts{suffix}.csv"), index=False)
    cols = ["receptor", "source", "ligand", "mode_used", "affinity",
            "centroid_to_site", "hbond_count", "hbond_min_dist",
            "pistack_dist", "pistack_angle", "leu_min_dist", "conserved_pose"]
    print(df[cols].to_string(index=False))

    reselected = df[df["mode_used"] != df["global_best_mode"]]
    if len(reselected):
        print(f"\nPose selection: {len(reselected)} of {len(df)} runs had their "
              f"global best pose OUTSIDE the orthosteric site.")
        print("For these, the best-scoring in-site pose was used instead:")
        for _, r in reselected.iterrows():
            print(f"  {r['receptor']}/{r['source']}/{r['ligand']}: "
                  f"mode {r['global_best_mode']} at {r['global_best_affinity']:+.2f} "
                  f"was off-site; used mode {r['mode_used']} at {r['affinity']:+.2f} "
                  f"(gap {r['affinity'] - r['global_best_affinity']:+.2f} kcal/mol)")
        print("  Report this selection explicitly - it is a methodological "
              "choice, not a detail.")
    never = df[~df["in_orthosteric_site"]]
    if len(never):
        print(f"\nWARNING: {len(never)} run(s) had NO pose in the orthosteric "
              f"site at all:")
        for _, r in never.iterrows():
            print(f"  {r['receptor']}/{r['source']}/{r['ligand']}: closest "
                  f"centroid {r['centroid_to_site']} A over {r['n_modes']} modes")
    if df["notes"].astype(str).str.len().sum():
        print("\nNOTES:")
        for _, r in df[df["notes"].astype(str) != ""].iterrows():
            print(f"  {r['receptor']}/{r['ligand']}: {r['notes']}")
    print(f"\nwrote results/h4_contacts{suffix}.csv")


if __name__ == "__main__":
    main()
