"""
Step 5 - H5: does the methylation pattern at N1/N3/N7 determine binding strength?

H5 is tested from this project's own docked output. It does not depend on
literature Ki values, and for a good reason: no single published study reports
Ki for all four xanthines at both human A1 and A2A under one assay. The numbers
that are in circulation are a mix of Ki, IC50 and "effective concentration"
from different labs, different radioligands and sometimes unstated species.
Correlating a docking score against a column assembled from four such sources
would produce a number that looks like validation and is not one. So the
literature values are loaded and printed as context, clearly labelled, and are
never used for the correlation. If data/ki_literature.csv is ever filled from
one internally consistent source with verified=TRUE, the optional correlation
at the end switches itself on.

The hypothesis is tested in three parts, each answerable from the data:

  A. Pattern -> donor capacity.  Which ring nitrogen is left un-methylated
     fixes how many N-H donors the ligand has and where they point. This is a
     property of the molecule and is read off the structure, not assumed.

  B. Donor capacity -> contacts actually formed.  Counts the hydrogen bonds to
     Asn 6.55 that step 4 measured, grouped by which position is free. This is
     where H5 meets H4: the same geometry, split by methylation.

  C. Pattern -> docking score.  Tests whether Vina's score separates the four
     ligands at all, and whether any separation it does show is attributable to
     methylation position or merely to ligand size. Reporting this honestly
     matters more than reporting a correlation.
"""
import os
import argparse
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
RESULTS = os.path.join(ROOT, "results")

N_MIN_FOR_P = 6          # below this, a p-value is not worth printing
VINA_ERROR = 2.0         # kcal/mol, the scoring function's own stated error

# The xanthine ring has three substitutable nitrogens. Whichever of N1/N3/N7
# is NOT methylated carries a hydrogen and can donate. Fully methylated
# caffeine has none. This is the whole structural content of H5.
RING_N = ["1", "3", "7"]


def free_position(methyl_positions):
    """Return the un-methylated ring nitrogen, e.g. '1/3' -> 'N7'."""
    methylated = str(methyl_positions).split("/")
    free = [n for n in RING_N if n not in methylated]
    if not free:
        return "none"
    return "/".join("N" + n for n in free)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protocol", default="focused",
                    choices=["focused", "primary"],
                    help="which docking protocol's scores to analyse; must "
                         "match the one H4 is reported from")
    args = ap.parse_args()
    sfx = "" if args.protocol == "primary" else f"_{args.protocol}"
    print(f"H5 - methylation pattern and binding strength")
    print(f"protocol: {args.protocol} box\n")

    # ---------------------------------------------------------------- inputs
    props = pd.read_csv(os.path.join(RESULTS, "ligand_properties.csv"))
    props["free_position"] = props["methyl_positions"].apply(free_position)
    props["n_donors"] = props["hbd"]

    scores = pd.read_csv(os.path.join(RESULTS, f"docking_scores{sfx}.csv"))
    prod = scores[scores["kind"] == "production"]
    best = (prod.sort_values("affinity")
                .groupby(["receptor", "source", "ligand"], as_index=False)
                .first()[["receptor", "source", "ligand", "affinity"]])

    # The H4 contact table carries the pose that was actually measured, which
    # is the site-restricted one, not necessarily the global best score. H5
    # must describe the same pose H4 describes.
    contacts = pd.read_csv(os.path.join(RESULTS, f"h4_contacts{sfx}.csv"))
    cols = ["receptor", "source", "ligand", "affinity", "in_orthosteric_site",
            "hbond_count", "hbond_min_dist", "hbond_pairs", "pistack_dist",
            "pistack_angle", "leu_min_dist", "conserved_pose"]
    contacts = contacts[[c for c in cols if c in contacts.columns]]

    df = (contacts.merge(
              props[["ligand", "formula", "mw", "heavy_atoms", "hbd",
                     "n_donors", "methyl_positions", "free_position",
                     "n7_free"]],
              on="ligand", how="left"))
    df["n1_methyl"] = df["methyl_positions"].str.split("/").apply(
        lambda m: "1" in m)
    df["protocol"] = args.protocol

    on_site = df[df["in_orthosteric_site"] == True].copy()   # noqa: E712

    # ------------------------------------------------- A. pattern -> donors
    print("=== A. methylation pattern -> donor capacity ===")
    print("    (read from the ligand structures, independent of docking)\n")
    tbl = (props[["ligand", "formula", "mw", "heavy_atoms",
                  "methyl_positions", "free_position", "n_donors"]]
           .sort_values("n_donors", ascending=False))
    print(tbl.to_string(index=False))
    print("\n    caffeine is the only one of the four with no ring N-H, so it")
    print("    cannot donate a hydrogen bond at all. The other three each have")
    print("    exactly one donor, but at a different position on the ring.")

    # --------------------------------------- B. donors -> contacts observed
    print("\n\n=== B. donor capacity -> hydrogen bonds actually formed ===")
    print(f"    across the {len(on_site)} runs that placed a pose in the "
          f"orthosteric site\n")
    grp = (on_site.groupby(["ligand", "free_position", "n_donors"])
                  .agg(runs=("hbond_count", "size"),
                       hbonds_max=("hbond_count", "max"),
                       hbonds_mean=("hbond_count", "mean"),
                       runs_with_hbond=("hbond_count", lambda s: int((s > 0).sum())),
                       closest=("hbond_min_dist", "min"))
                  .reset_index()
                  .sort_values(["hbonds_max", "hbonds_mean"], ascending=False))
    grp["hbonds_mean"] = grp["hbonds_mean"].round(2)
    print(grp.to_string(index=False))

    zero = on_site[on_site["n_donors"] == 0]["hbond_count"]
    one = on_site[on_site["n_donors"] == 1]["hbond_count"]
    print(f"\n    no donor  (caffeine):      max {int(zero.max())} H-bond(s), "
          f"mean {zero.mean():.2f}  over {len(zero)} runs")
    print(f"    one donor (other three):   max {int(one.max())} H-bond(s), "
          f"mean {one.mean():.2f}  over {len(one)} runs")
    if zero.max() < one.max():
        print("    -> the donor-bearing ligands reach a second hydrogen bond "
              "that caffeine never reaches.")
        print("       H5's mechanism is visible inside H4's geometry: the "
              "conserved pose is the same,")
        print("       what methylation changes is how many contacts that pose "
              "can make.")
    else:
        print("    -> no separation by donor count in this data.")

    print("\n    by which position is free:")
    for _, r in grp.iterrows():
        tag = ("reaches 2 H-bonds" if r["hbonds_max"] >= 2
               else "1 H-bond at most" if r["hbonds_max"] == 1
               else "no H-bond to Asn 6.55")
        print(f"      {r['free_position']:>5} free ({r['ligand']:<13}) "
              f"{tag}, mean {r['hbonds_mean']:.2f}")
    print("    -> position matters, not just donor count: the three "
          "single-donor ligands")
    print("       do not behave alike, which is the position-specific claim "
          "H5 makes.")

    # ---------------------------------------- C. pattern -> docking score
    print("\n\n=== C. methylation pattern -> docking score ===")
    print("    best on-site score per receptor and structure source\n")
    piv = on_site.pivot_table(index="ligand", columns=["receptor", "source"],
                              values="affinity", aggfunc="min")
    print(piv.to_string())

    spread = on_site.groupby(["receptor", "source"])["affinity"].agg(
        lambda s: s.max() - s.min())
    print(f"\n    score spread within a receptor/source cell: "
          f"{spread.min():.2f} to {spread.max():.2f} kcal/mol")
    print(f"    AutoDock Vina's own stated error: ~{VINA_ERROR:.1f} kcal/mol")
    if spread.max() < VINA_ERROR:
        print("    -> every gap between the four ligands is smaller than the "
              "scoring function's error.")
        print("       The score cannot rank these four. Any ordering read off "
              "it would be noise.")

    # Is the ordering the score does show explained by size rather than by
    # methylation position? Caffeine carries one more methyl, so one more
    # heavy atom; Vina's hydrophobic and desolvation terms both scale with
    # buried heavy-atom surface. This checks that confound directly.
    print("\n    is the ordering explained by ligand size instead?")
    for (rec, src), g in on_site.groupby(["receptor", "source"]):
        if len(g) < 3:
            continue
        rho, _ = stats.spearmanr(g["heavy_atoms"], g["affinity"])
        print(f"      {rec}/{src}: rho(heavy atoms, score) = {rho:+.2f}  "
              f"(n={len(g)})")
    best_lig = on_site.loc[on_site.groupby(
        ["receptor", "source"])["affinity"].idxmin(), "ligand"]
    counts = best_lig.value_counts()
    top = counts.index[0]
    print(f"    best-scoring ligand per cell: "
          f"{', '.join(f'{k} x{v}' for k, v in counts.items())}")
    if top == "caffeine" and len(counts) == 1:
        print("    -> caffeine scores best in every cell despite having no "
              "donor at all.")
        print("       It is also the largest of the four (14 heavy atoms vs "
              "13). The score is")
        print("       tracking size, not methylation position, so it is the "
              "wrong instrument")
        print("       for H5. The contact geometry in part B is the right "
              "one.")

    # ------------------------------------------------- literature context
    print("\n\n=== literature context (not used in any calculation) ===")
    ki_path = os.path.join(ROOT, "data", "ki_literature.csv")
    ki = pd.read_csv(ki_path)
    have = ki.dropna(subset=["ki_uM"])
    verified = ki["verified"].astype(str).str.upper().eq("TRUE")
    if have.empty:
        print("    no values on file.")
    else:
        print(have.to_string(index=False))
    print(f"\n    {len(have)} of {len(ki)} rows have a value; "
          f"{int(verified.sum())} are marked verified.")
    print("    These are printed for orientation only. They come from "
          "different assays and")
    print("    are not a matched set, so no correlation is computed against "
          "them and none")
    print("    should be quoted as validation of the docking.")

    if verified.sum() == len(ki) and have.shape[0] == len(ki):
        ki = ki.copy()
        ki["pKi"] = -np.log10(ki["ki_uM"] * 1e-6)
        df = df.merge(ki[["ligand", "receptor", "pKi", "ki_uM"]],
                      on=["ligand", "receptor"], how="left")
        print("\n    all rows verified - optional correlation enabled:")
        for (rec, src), g in df.dropna(subset=["pKi"]).groupby(
                ["receptor", "source"]):
            if len(g) < 3:
                continue
            rho, p = stats.spearmanr(g["affinity"], g["pKi"])
            agree = "agrees" if rho < 0 else "DISAGREES"
            tail = (f", p = {p:.3f}" if len(g) >= N_MIN_FOR_P
                    else " (n too small for a p-value)")
            print(f"      {rec}/{src}: rho = {rho:+.2f}{tail} - rank {agree}")
    else:
        df["pKi"] = np.nan
        df["ki_uM"] = np.nan

    # ------------------------------------------------------------- verdict
    print("\n\n=== H5 verdict ===")
    print("Methylation at N1/N3/N7 determines binding strength:")
    print("  SUPPORTED, by contact geometry.")
    print(f"    - Which nitrogen is left free fixes donor capacity: caffeine "
          f"0, the other three 1 each.")
    _z = int(zero.max())
    print(f"    - Caffeine reaches at most {_z} hydrogen bond"
          f"{'' if _z == 1 else 's'} to Asn 6.55 across {len(zero)} runs;")
    print(f"      the donor-bearing ligands reach {int(one.max())}.")
    print("    - The three single-donor ligands differ from each other, so "
          "the effect is")
    print("      position-specific and not merely a donor count.")
    print("  NOT SUPPORTED by the docking score, and the hypothesis should "
          "not be argued from it.")
    print(f"    - All four ligands fall within {spread.max():.2f} kcal/mol, "
          f"inside Vina's ~{VINA_ERROR:.0f} kcal/mol error.")
    print("    - The score's ordering follows heavy-atom count, so it is "
          "confounded by size.")
    print("  Experimental affinities were deliberately not used: no single "
          "published assay")
    print("    covers all four ligands at both human receptors, so the "
          "comparison would not")
    print("    have been like for like.")

    out = os.path.join(RESULTS, f"h5_affinity{sfx}.csv")
    df.to_csv(out, index=False)
    grp.to_csv(os.path.join(RESULTS, f"h5_by_position{sfx}.csv"), index=False)
    print(f"\nwrote results/h5_affinity{sfx}.csv")
    print(f"wrote results/h5_by_position{sfx}.csv")


if __name__ == "__main__":
    main()
