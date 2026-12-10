r"""
Step 00 - undo the damage a run of 02_prepare_receptors.py does when the raw
downloads are missing, and stop it happening again.

Why this exists
---------------
02_prepare_receptors.py takes its inputs from data/receptors/raw/ OR from
anything in data/receptors/ that is not one of its own outputs. Its skip-list
covers _clean.pdb, _clean.pdbqt, _ref_ligand.pdb and _ref_ligand.pdbqt -- but
NOT _clean_original.pdb. So in a package that ships the prepared structures
without raw/, step 02 finds the two *_clean_original.pdb files and treats them
as fresh downloads.

Two things then go wrong:

1. _clean_original.pdb is the file as it was BEFORE 02c_renumber.py ran. For
   5N2S that means the -1105 offset is still in place: its residues run
   1002-1400, so there is no residue 270 at all and 02b_assign_receptors.py
   cannot find the Thr270 signature. That is the "could not classify" error.
   (5MZP classifies only by luck -- it happens to carry a MET at 270 in its
   own numbering.)

2. _clean_original.pdb already has its HETATM records removed, so step 02 finds
   no co-crystal ligand, reports "ligand None", and overwrites
   results/structure_manifest.json with two entries that have no ligand and no
   box centre. The real reference ligands are NOT lost -- they are still in
   data/receptors/*_ref_ligand.pdb(qt) -- but the manifest that points at them
   is gone.

This script restores the manifest, deletes the files the bad run produced, and
adds _clean_original to step 02's skip-list so a re-run is harmless.

Safe to run more than once. Run it from the folder that contains scripts\:
    python scripts\00_repair.py
"""
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
RESULTS = os.path.join(ROOT, "results")
REC = os.path.join(ROOT, "data", "receptors")

GOOD_STEMS = {"A1_AlphaFold", "A1_Experimental_5N2S",
              "A2A_AlphaFold", "A2A_Experimental_5MZP"}


def say(ok, text):
    print(("  ok   " if ok else "  FIX  ") + text)


def restore_manifest():
    live = os.path.join(RESULTS, "structure_manifest.json")
    backup = os.path.join(RESULTS, "structure_manifest.backup.json")
    if not os.path.exists(backup):
        say(False, "no structure_manifest.backup.json to restore from - skipped")
        return
    stems = set()
    if os.path.exists(live):
        try:
            stems = {e.get("stem") for e in json.load(open(live))}
        except Exception:
            stems = set()
    if stems == GOOD_STEMS:
        say(True, "results/structure_manifest.json is the good one")
        return
    shutil.copyfile(backup, live)
    say(False, "results/structure_manifest.json was overwritten - restored from backup")


def remove_junk():
    n = 0
    for name in sorted(os.listdir(REC)):
        if "_clean_original_" in name or name.startswith("A1_Experimental_5N2S_clean_original_") \
           or name.startswith("A2A_Experimental_5MZP_clean_original_"):
            os.remove(os.path.join(REC, name))
            print("         removed data/receptors/" + name)
            n += 1
    say(n == 0, f"{n} file(s) left over from the bad run removed"
        if n else "no left-over files from a bad run")


def patch_step02():
    path = os.path.join(HERE, "02_prepare_receptors.py")
    src = open(path, encoding="utf-8").read()
    old = ('    generated = ("_clean.pdb", "_clean.pdbqt", '
           '"_ref_ligand.pdb", "_ref_ligand.pdbqt")')
    new = ('    generated = ("_clean.pdb", "_clean.pdbqt", '
           '"_ref_ligand.pdb", "_ref_ligand.pdbqt",\n'
           '                 "_clean_original.pdb", "_clean_original.pdbqt")')
    if new in src:
        say(True, "02_prepare_receptors.py already skips *_clean_original.pdb")
        return
    if old not in src:
        say(False, "could not find the skip-list in 02_prepare_receptors.py - "
                   "leave it alone and run the analysis only")
        return
    open(path, "w", encoding="utf-8").write(src.replace(old, new))
    say(False, "02_prepare_receptors.py now skips *_clean_original.pdb")


def check_ligands():
    want = ["A1_Experimental_5N2S_ref_ligand.pdbqt",
            "A2A_Experimental_5MZP_ref_ligand.pdbqt"]
    missing = [w for w in want if not os.path.exists(os.path.join(REC, w))]
    if missing:
        say(False, "MISSING reference ligand(s): " + ", ".join(missing) +
                   " - the redocking control cannot run without them")
        return False
    say(True, "both reference ligands (8K8, CFF) are present - "
              "the redocking control can run")
    return True


def check_numbering():
    for stem, resi, expect in (("A1_Experimental_5N2S", 270, "THR"),
                               ("A2A_Experimental_5MZP", 270, "MET")):
        path = os.path.join(REC, stem + "_clean.pdb")
        found = None
        with open(path) as fh:
            for line in fh:
                if line.startswith("ATOM") and line[12:16].strip() == "CA" \
                        and int(line[22:26]) == resi:
                    found = line[17:20].strip()
                    break
        say(found == expect,
            f"{stem}_clean.pdb residue {resi} is {found} (expected {expect})")


if __name__ == "__main__":
    print("=== 00 repair")
    restore_manifest()
    remove_junk()
    patch_step02()
    check_numbering()
    ok = check_ligands()
    print("\nDone. The prepared structures, poses and scores in this package are "
          "unchanged;\nnothing a bad run of step 02 does touches them.")
    sys.exit(0 if ok else 1)
