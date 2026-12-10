"""
Step 2c - Put every experimental structure into canonical UniProt numbering
and remove crystallisation fusion partners.

Why this exists: crystal structures of GPCRs are not numbered like the
sequence. In 5N2S the receptor is offset by -1105 and residues 1002-1104 are
a BRIL fusion; in 5MZP the receptor is already canonical but BRIL sits at
1001-1106. Addressing residues such as Asn 6.55 by a hard-coded number
against the raw file measures whatever happens to carry that number - in
5N2S, a leucine. Every contact measured downstream would be wrong, and
plausibly so, which is worse than an error.

Method: each experimental structure is split into contiguous residue blocks.
Every block is aligned against BOTH AlphaFold models (which use canonical
numbering) at every integer offset, and kept only if it matches one of them
well. The model that wins also identifies the receptor, so this replaces
guessing identity from a filename or a single marker residue.
"""
import os
import json
import shutil
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
RESULTS = os.path.join(ROOT, "results")
REC = os.path.join(ROOT, "data", "receptors")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}
MIN_IDENTITY = 0.70    # a block below this is not the receptor
MIN_BLOCK = 8          # ignore very short fragments
BLOCK_GAP = 5          # a numbering jump larger than this starts a new block


def ca_sequence(path):
    seq = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                seq[int(line[22:26])] = THREE_TO_ONE.get(line[17:20].strip(), "X")
    return seq


def blocks_of(seq):
    ks = sorted(seq)
    if not ks:
        return []
    out, start, prev = [], ks[0], ks[0]
    for k in ks[1:]:
        if k - prev > BLOCK_GAP:
            out.append((start, prev))
            start = k
        prev = k
    out.append((start, prev))
    return out


def best_offset(block, xseq, mseq):
    """Offset mapping this block onto the model sequence, with its identity."""
    a, b = block
    present = [i for i in range(a, b + 1) if i in xseq]
    if len(present) < MIN_BLOCK:
        return None, 0.0
    lo = min(mseq) - a
    hi = max(mseq) - a
    best, score = None, -1
    for off in range(lo - 1, hi + 2):
        hits = sum(1 for i in present
                   if (i + off) in mseq and xseq[i] == mseq[i + off])
        if hits > score:
            best, score = off, hits
    return best, score / len(present)


def renumber(path, out_path, keep_map):
    """Rewrite a PDB keeping only mapped residues, renumbered canonically."""
    n = 0
    with open(path) as fh, open(out_path, "w") as out:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            old = int(line[22:26])
            if old not in keep_map:
                continue
            new = keep_map[old]
            out.write(line[:22] + f"{new:>4}" + line[26:])
            n += 1
        out.write("END\n")
    return n


def main():
    manifest = json.load(open(os.path.join(RESULTS, "structure_manifest.json")))
    models = {}
    for e in manifest:
        if e["cocrystal_ligand"] is None:          # AlphaFold model
            models[e["stem"]] = ca_sequence(os.path.join(ROOT, e["clean_pdb"]))
    if not models:
        raise SystemExit("No AlphaFold model found to use as the numbering reference.")

    for e in manifest:
        stem = e["stem"]
        clean = os.path.join(ROOT, e["clean_pdb"])

        if stem in models:
            e["numbering"] = "canonical (AlphaFold model)"
            e["matched_model"] = stem
            print(f"{stem:<28} model - canonical numbering, left as is")
            continue

        xseq = ca_sequence(clean)
        results = []
        for mstem, mseq in models.items():
            kept, dropped, mapping = [], [], {}
            for blk in blocks_of(xseq):
                off, ident = best_offset(blk, xseq, mseq)
                if off is not None and ident >= MIN_IDENTITY:
                    kept.append((blk, off, ident))
                    for i in range(blk[0], blk[1] + 1):
                        if i in xseq:
                            mapping[i] = i + off
                else:
                    dropped.append((blk, ident))
            results.append((len(mapping), mstem, kept, dropped, mapping))

        n_mapped, mstem, kept, dropped, mapping = max(results, key=lambda r: r[0])
        if n_mapped < 100:
            raise SystemExit(f"{stem}: only {n_mapped} residues aligned to any "
                             f"model - inspect this structure by hand.")

        # extend the residue map to every atom record of kept residues,
        # including side-chain-only residues absent from the CA map
        full_map = dict(mapping)
        offsets = {off for _, off, _ in kept}
        with open(clean) as fh:
            for line in fh:
                if line.startswith(("ATOM", "HETATM")):
                    r = int(line[22:26])
                    if r in full_map:
                        continue
                    for (a, b), off, _ in kept:
                        if a <= r <= b:
                            full_map[r] = r + off
                            break

        backup = os.path.join(REC, f"{stem}_clean_original.pdb")
        if not os.path.exists(backup):
            shutil.copy(clean, backup)
        n_atoms = renumber(backup, clean, full_map)
        subprocess.run(
            ["obabel", clean, "-O", os.path.join(REC, f"{stem}_clean.pdbqt"),
             "-xr", "--partialcharge", "gasteiger"],
            check=True, capture_output=True,
        )

        e["numbering"] = "renumbered to canonical"
        e["matched_model"] = mstem
        e["n_protein_atoms"] = n_atoms
        e["renumbering"] = [
            dict(block=[b[0], b[1]], offset=off, identity=round(ident, 3))
            for b, off, ident in kept
        ]
        e["dropped_blocks"] = [
            dict(block=[b[0], b[1]], best_identity=round(ident, 3),
                 reason="below identity threshold - fusion partner or tag")
            for b, ident in dropped
        ]

        print(f"{stem:<28} -> matches {mstem}")
        for b, off, ident in kept:
            print(f"    kept    {b[0]:>5}-{b[1]:<5} offset {off:+6d}  "
                  f"identity {ident:.0%}")
        for b, ident in dropped:
            print(f"    DROPPED {b[0]:>5}-{b[1]:<5} best identity {ident:.0%} "
                  f"(fusion partner / tag)")
        print(f"    {n_atoms} atoms kept, canonical numbering")

    with open(os.path.join(RESULTS, "structure_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=2)
    print("\nmanifest updated")


if __name__ == "__main__":
    main()
