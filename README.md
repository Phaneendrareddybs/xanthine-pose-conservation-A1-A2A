# H4 and H5 — xanthine binding at adenosine A₁ and A₂ₐ

Everything needed to reproduce the two hypotheses Phaneendra owns, and nothing
belonging to H1, H2 or H3.

- **H4** — all four xanthines (caffeine, theophylline, theobromine,
  paraxanthine) share a conserved binding pose: a hydrogen bond to Asn 6.55
  (**N254** in A₁, **N253** in A₂ₐ), a π-stack against Phe 45.52 (**F171** /
  **F168**), packed against a leucine (**L250** / **L249**).
- **H5** — methylation at N1, N3 and N7 sets binding strength. Specifically:
  caffeine's N7-methyl blocks the hydrogen bond to Asn 6.55, so theophylline,
  which has no N7-methyl, should bind more strongly.

Dashboard: see the project thread for the link. It reads the same result files
this README produces.

---

## 1. What to run, in order

Run every command from the folder that *contains* `scripts\`, not from inside
it. Windows Command Prompt throughout — there is no `.sh` step in this list.

```bat
python scripts\01_prepare_ligands.py
python scripts\02_prepare_receptors.py
python scripts\02c_renumber.py
python scripts\02b_assign_receptors.py
python scripts\03_dock.py            --protocol focused
python scripts\04_contacts_h4.py     --protocol focused
python scripts\05_affinity_h5.py     --protocol focused
```

Or run `run_h4_h5.bat` (below), which does the same thing and stops at the
first failure.

**The order 02 → 02c → 02b is not a typo.** `02c_renumber.py` has to run
before `02b_assign_receptors.py`, because 02b identifies each receptor from the
residue at position 7.35 and transfers box centres by superposition, and both
of those need canonical numbering to mean anything.

| Step | What it does | Writes |
| --- | --- | --- |
| `01_prepare_ligands.py` | SMILES → 3D conformer → PDBQT for all four xanthines | `data/ligands/*.sdf`, `*.pdbqt`, `results/ligand_properties.csv` |
| `02_prepare_receptors.py` | Strips waters, finds the co-crystallised ligand, sets the grid box | `data/receptors/*_clean.pdb`, `*.pdbqt`, `*_ref_ligand.pdb` |
| `02c_renumber.py` | Canonical GPCR numbering; drops the BRIL fusion | rewrites the cleaned receptor PDBs |
| `02b_assign_receptors.py` | Decides A₁ vs A₂ₐ from sequence; places boxes on the AlphaFold models | `results/receptor_map.json` |
| `03_dock.py` | Redocking control first, then 4 ligands × 4 structures | `data/poses/*.pdbqt`, `*.log`, `results/docking_scores_{protocol}.csv` |
| `04_contacts_h4.py` | Measures the three H4 contacts on every top in-site pose | `results/h4_contacts_{protocol}.csv` |
| `05_affinity_h5.py` | Methylation → donor capacity → contacts → score, for H5 | `results/h5_affinity_{protocol}.csv`, `results/h5_by_position_{protocol}.csv` |

Optional, for figures rather than analysis:

```bat
pip install pymol-open-source
python scripts\06_render_pymol.py --pose A2A_xray_caffeine_focused
python scripts\06_render_pymol.py --all
```

### A trap worth knowing about before you re-run anything

Steps 01 to 03 rebuild the structures and redo the docking, and they need the
**original downloads** in `data\receptors\raw\` plus `vina.exe`. The package
ships what those steps produced, not what they need.

If `raw\` is empty, `02_prepare_receptors.py` falls back to anything in
`data\receptors\` that is not one of its own outputs — and its skip-list did
not cover `*_clean_original.pdb`. So it picks those two files up as if they
were fresh downloads. Two things then break:

1. `*_clean_original.pdb` is the file as it was **before** `02c_renumber.py`
   ran. For 5N2S that means the −1105 offset is still there: its residues run
   1002–1400, so there is no residue 270 at all, and `02b_assign_receptors.py`
   reports **"could not classify — check this structure by hand"**. 5MZP
   classifies only by luck, because it happens to carry a MET at 270 in its own
   numbering.
2. Those files already have their HETATM records removed, so step 02 finds no
   co-crystal ligand, prints `ligand None`, and overwrites
   `results/structure_manifest.json` with two entries that have no ligand and
   no box centre.

The reference ligands themselves are **not** lost — 8K8 and CFF are still in
`data/receptors/*_ref_ligand.pdb` and `.pdbqt`, so the redocking control can
still run. It is the manifest pointing at them that gets wiped.

`scripts\00_repair.py` undoes all of it: restores the manifest from
`results/structure_manifest.backup.json`, deletes the files the bad run wrote,
adds `_clean_original` to step 02's skip-list, and checks that Thr270 / Met270
and both reference ligands are where they should be. It is safe to run any
number of times and both `.bat` files run it first.

One more thing: **`02c_renumber.py` is not idempotent.** Running it on files
that are already canonically numbered will renumber them again and break them.
That is why it only ever belongs inside a full run that starts from `raw\`.

### `run_h4_h5.bat`

`run_h4_h5.bat` runs the analysis only — step 00 (repair), 04 and 05. Use
`run_full_pipeline.bat` when you have `raw\` and `vina.exe` and want to redo
the docking too. Both take an optional protocol argument, e.g.
`run_h4_h5.bat primary`.

```bat
@echo off
setlocal
set PROTO=%1
if "%PROTO%"=="" set PROTO=focused
set PATH=%PATH%;C:\Program Files (x86)\OpenBabel-3.1.1

echo === 01 ligands
python scripts\01_prepare_ligands.py                   || goto :failed
echo === 02 receptors
python scripts\02_prepare_receptors.py                 || goto :failed
echo === 02c renumber   (must precede 02b)
python scripts\02c_renumber.py                         || goto :failed
echo === 02b assign receptors and boxes
python scripts\02b_assign_receptors.py                 || goto :failed
echo === 03 dock  (control first, then 16 pairs) protocol=%PROTO%
python scripts\03_dock.py        --protocol %PROTO%    || goto :failed
echo === 04 H4 contacts
python scripts\04_contacts_h4.py --protocol %PROTO%    || goto :failed
echo === 05 H5 affinity
python scripts\05_affinity_h5.py --protocol %PROTO%    || goto :failed

echo.
echo Done. Check the redocking control in results\docking_scores_%PROTO%.csv
echo BEFORE reading anything else: both control rows must show rmsd_to_xtal under 2.0.
goto :eof

:failed
echo.
echo FAILED at the step above. Nothing downstream was run.
exit /b 1
```

### Two protocols, and why both exist

`--protocol` picks the grid box, and every script writes a separate file per
protocol so the two runs can never be mixed up:

| Protocol | Box | Use |
| --- | --- | --- |
| `focused` | 12 Å | **The one to report.** Validates best, and keeps the A₁ AlphaFold poses in the orthosteric site. |
| `primary` | 16 Å | Wider search. Kept as a sensitivity check. |

**H4 and H5 must be reported from the same protocol.** This was a real bug:
`05_affinity_h5.py` used to hard-code the 16 Å score file while
`04_contacts_h4.py` and the dashboard used the 12 Å one, so the two hypotheses
were being described from different runs with nothing on the page saying so.
Both scripts now take `--protocol` and default to `focused`.

### Windows setup

```bat
pip install -r requirements.txt
```

That covers `01_prepare_ligands.py` and the dashboard. Ligand PDBQT files are
written by `scripts\pdbqt.py`, a small local writer, so Open Babel is not
needed for that step.

Only `02_prepare_receptors.py` and `03_dock.py` need native binaries:

- **Vina** — download `vina_1.2.3_win.exe`, rename it `vina.exe`, put it in
  `scripts\`.
- **Open Babel** — not on PATH by default. Every new Command Prompt window
  needs:
  `set PATH=%PATH%;C:\Program Files (x86)\OpenBabel-3.1.1`
- The Open Babel warning *"Failed to kekulize aromatic bonds"* on receptor
  conversion is harmless. Vina ignores receptor bond orders.
- This Open Babel build has **no InChI support**, so PLIP crashes with
  *"inchikey is not a recognised Open Babel format"*. Don't try to fix it —
  `04_contacts_h4.py` is the geometric fallback and is what the results use.

If Vina will not cooperate, run the docking elsewhere, copy `results\` and
`data\poses\` back, and run only the analysis and the dashboard locally. The
analysis does no docking.

---

## 1b. The Streamlit app

`streamlit_app.py` at the repository root is the dashboard as a Streamlit app —
the same sections, the same numbers, and the same 3D work (all four ligand
structures, the cartoon-plus-pocket-surface view, **Play approach** and
**Orbit**). It reads `results/`, `data/ligands/`, `data/receptors/` and
`data/poses/` at run time, so re-running the pipeline updates the app with no
code change. The protocol switch is in the sidebar.

Nothing is hard-coded: the three H4 criteria are recomputed in the app from the
raw measurements rather than read from the `conserved_pose` column, so if a
cutoff ever changes in `04_contacts_h4.py` the page will disagree with the CSV
and you will see it.

Run it locally:

```bat
python -m pip install -r requirements.txt
.\run_app.bat
```

or `python -m streamlit run streamlit_app.py`.

**Use `python -m streamlit`, not a bare `streamlit`.** pip puts the
`streamlit.exe` launcher in the `Scripts` folder of the Python install, which is
often not on PATH — that is what produces

```
'streamlit' is not recognized as an internal or external command
```

Going through `python -m` always finds it, because `python` is already on PATH.
`run_app.bat` now does that, and prints the install command if the module is
missing. (In PowerShell, remember the leading `.\` on the batch file.)

`dashboard.html` is still there and still works — it is the same thing as a
single file you can double-click or email, with no Python at all.

The older, fuller app is still at `app\streamlit_app.py` (it has the "How this
works", "Brain & neurons" and "Methods & provenance" tabs). Its teammate
"Whole project (H1-H5)" tab has been removed.

### The 3D views

3Dmol.js v2.4.2 is **shipped in `static/`**, taken unmodified from the official
npm package. Both the Streamlit app and `dashboard.html` load that local copy
first and only fall back to a CDN if it is missing, so the 3D views work with no
internet connection. It is BSD-3-Clause licensed, which permits redistribution
provided the copyright notice is kept — `static/3Dmol-LICENSE.txt` and the
header comment in the file itself are both included unchanged. Do not delete
them.

The folder is called `static/` for a reason: Streamlit serves it at
`/app/static/` when `enableStaticServing` is on, which is set in
`.streamlit/config.toml`. That is the **only** way a `components.html` iframe
can reach a file from the repository — a plain relative path such as
`lib/3Dmol-min.js` does not resolve inside the iframe, and the panels silently
fall back to the CDN. Commit `static/` and keep that config line.

No structure data comes over the network either: receptor coordinates, docked
poses and ligand SDFs are all written into the page or read from disk.

If a view ever fails it now says why, on the panel, and prints whether 3Dmol
loaded and whether WebGL is available:

- **"This browser has 3D graphics (WebGL) switched off."** Turn hardware
  acceleration on in the browser settings, or open it in another browser.
- **"The 3D view could not be built."** Something in 3Dmol itself failed; the
  message carries the error text.
- **"The 3D library did not load."** `static/3Dmol-min.js` is missing (or
  `enableStaticServing` is off) and the CDNs were unreachable.

One 3Dmol API note, since it cost a round trip: a model returned by
`viewer.addModel()` has **no `addStyle`**. To add a style on top of one already
set, use the third argument of `setStyle`: `model.setStyle(sel, style, true)`.
`addStyle` exists on the *viewer*, not on the model.

### Two Streamlit compatibility fixes (`app/compat.py`)

Both live in one small module that each entry point imports.

- **Tables with a blank number.** Streamlit serialises every table through
  Arrow, and Arrow cannot hold a column that mixes numbers and text. Writing
  wording such as `no on-site pose` into a float column therefore raised
  `ArrowInvalid: Could not convert 'no on-site pose' with type str: tried to
  convert to double` and blanked the whole page. The H5 on-site score table now
  formats **every** cell to text through `compat.na_text`, so the column is one
  type throughout and the wording still shows. A pandas `Styler` with `na_rep`
  does *not* work here — Streamlit draws its own `None` for a null cell.
  `compat.install_table_guard()` wraps `st.dataframe` and `st.table` as a safety
  net: any column that still mixes types is rendered as text rather than
  crashing. Run with `H4H5_TABLE_AUDIT=1` to print the name of any table the
  guard has to step in for; as shipped, none do.
- **`st.components.v1.html` is deprecated** and is removed after 2026-06-01;
  `st.iframe` replaces it. `compat.embed_html` uses `st.iframe` where the
  installed Streamlit has it and falls back to `components.html` where it does
  not, so the app runs on both. `requirements.txt` asks for `streamlit>=1.49`,
  which is the floor for `width="stretch"`.

The same table also used to **drop a whole column** when no ligand reached the
site in it — which under the 16 Å box hides the fact that A₁ / AlphaFold was run
at all. It is now reindexed onto every ligand and every receptor/source that was
run, so those four runs read `no on-site pose` instead of disappearing, and the
caption names them.

### Deploying to Streamlit Community Cloud

1. Push this folder to a GitHub repository. Commit `results/`, `data/ligands/`,
   `data/receptors/`, `data/poses/` and `static/` — **the app reads them all**.
   You do not need `data/receptors/raw/` (if you ever add it, it is only for
   steps 01-03).
2. Go to https://share.streamlit.io and connect the repository.
3. Set **Main file path** to `streamlit_app.py`.
4. Deploy.

Two things that decide whether it works:

- **`requirements.txt` is the app's dependencies only** — streamlit, pandas,
  numpy, plotly. `scipy` and `rdkit` are needed to *re-run* the pipeline, not to
  read its results, and are in `requirements-pipeline.txt` instead. Keeping rdkit
  out of `requirements.txt` is deliberate: it is large, slow to install, and
  Community Cloud does not need it.
- **Every path in the app is relative to the repository**, so there is nothing
  local to fix up. The deployed app does no docking and runs no Vina; it reads
  the committed result files, which keeps it inside Community Cloud's memory
  limit and makes it load immediately.

The 3D views load 3Dmol.js from a CDN (cdnjs, with jsdelivr and unpkg as
fallbacks). The coordinates themselves are written into the page, so only the
library needs the network.

---

## 2. What each output means

### `results/docking_scores_{protocol}.csv`

One row per Vina mode. `kind=control` rows are the redocking validation;
`kind=production` rows are the 16 ligand–receptor complexes.

| Column | Meaning |
| --- | --- |
| `mode` | Vina pose rank, 1 = best scoring |
| `affinity` | Vina score, kcal/mol, more negative = better |
| `rmsd_to_xtal` | Control rows only: how far the redocked ligand landed from the crystal pose |
| `box` | Grid box edge, Å |

### `results/h4_contacts_{protocol}.csv` — the H4 answer

One row per complex. The three criteria, with the cutoffs hard-coded in
`04_contacts_h4.py`:

| Column | Criterion | Cutoff |
| --- | --- | --- |
| `hbond_count`, `hbond_min_dist`, `hbond_pairs` | H-bond to Asn 6.55, **donor–acceptor pairs only** | ≤ 3.5 Å |
| `pistack_dist`, `pistack_angle` | π-stack with Phe 45.52, ring centroid to ring centroid | ≤ 5.0 Å **and** ≤ 30° from parallel |
| `leu_min_dist` | Closest heavy-atom approach to the leucine | ≤ 4.5 Å |
| `conserved_pose` | All three above met | — |

Supporting columns:

- `in_orthosteric_site` / `centroid_to_site` — whether the measured pose sits
  in the real pocket. The site centre is the midpoint of the Phe 45.52 ring
  centroid and the Asn 6.55 amide; the radius is 7 Å.
- `global_best_mode` / `global_best_on_site` — Vina's own global minimum is
  sometimes **outside** the site. When that happens the script measures the
  best pose that *is* in the site and records both, so the substitution is
  visible rather than silent.
- `polar_contacts_any` — the loose count: every ligand N/O within 3.5 Å of ND2
  or OD1, donor–acceptor or not. Kept beside `hbond_count` so the difference
  can be inspected. **Do not report this one as hydrogen bonds.**

### `results/h5_affinity_{protocol}.csv` and `h5_by_position_{protocol}.csv` — the H5 answer

`h5_affinity` is the H4 contact table joined to each ligand's methylation
pattern: `methyl_positions`, `free_position`, `n7_free`, `n_donors`, `hbd`.

`h5_by_position` aggregates per ligand: `hbonds_mean`, `hbonds_max`,
`runs_with_hbond`, `closest`. This is the table H5 turns on.

---

## 3. How the decision rules are applied

Write **"reject H₀"** or **"fail to reject H₀"**. Never "accept".

### H4

- **H₁** — every ligand hydrogen-bonds to Asn 6.55 and π-stacks with
  Phe 45.52.
- **H₀** — at least one ligand is missing one of those contacts in at least
  one receptor.
- **Rule** — reject H₀ *only if* both contacts appear in **all eight** pairs,
  in at least 8 of 10 seeded runs each.

Applied: count the rows where `conserved_pose` is `True`. If it is not every
row, H₀ stands.

```bat
python -c "import csv;r=list(csv.DictReader(open(r'results\h4_contacts_focused.csv')));print(sum(x['conserved_pose']=='True' for x in r),'of',len(r))"
```

**Current result, `focused`: 7 of 16 — fail to reject H₀.** The failure is not
spread evenly, and that is the finding worth writing up:

| Criterion | Met |
| --- | --- |
| Pose inside the orthosteric site | 15 / 16 |
| π-stack with Phe 45.52 | 12 / 16 |
| Hydrophobic contact to Leu | 15 / 16 |
| **Hydrogen bond to Asn 6.55** | **9 / 16** |
| All three together | 7 / 16 |

So the aromatic sandwich — π-stack plus leucine packing — is close to
universal, and the hydrogen bond is what is not conserved. Report H4 as a
split result in those terms, not as "supported".

### H5

- **H₁** — methylation at N1/N3/N7 sets binding strength; caffeine's
  N7-methyl blocks the Asn 6.55 hydrogen bond, so theophylline binds more
  strongly.
- **H₀** — the methylation pattern does not predict binding strength;
  N7-methylated and non-N7-methylated ligands form the same contacts and score
  alike.
- **Rule** — reject H₀ if the Asn 6.55 hydrogen bond is lost in the
  N7-methylated ligands (caffeine, theobromine) and kept in theophylline and
  paraxanthine, **and** the score difference runs the same way.

Applied in three parts, all from this project's own output:

1. **Methylation fixes donor capacity.** Chemistry, not a result. Asn 6.55
   offers one donor (ND2) and one acceptor (OD1). Caffeine is methylated at
   N1, N3 and N7, has no N–H, and can therefore form **at most one** hydrogen
   bond to it. The other three keep one free N–H and can donate and accept at
   once, so **two**. This reproduces both crystal references exactly: 8K8 in
   5N2S makes 2, caffeine in 5MZP makes 1.
2. **Donor capacity does show up in the bonds formed** — caffeine never
   exceeds one hydrogen bond in any in-site pose; the three with a free N–H
   reach two.
3. **But the position does not behave as H5 predicts, and the score resolves
   nothing.** `h5_by_position_focused.csv` ranks **theobromine** first at 1.50
   mean hydrogen bonds (closest 2.91 Å) — and theobromine **is** methylated at
   N7. Theophylline, the N7-free ligand H5 names, comes second at 1.00. The
   N7-methyl does not block the bond. On score, the whole four-ligand spread
   is under 0.40 kcal/mol, inside Vina's own ~2 kcal/mol error, and the weak
   ordering that does appear tracks **heavy-atom count**: caffeine scores best
   despite having no hydrogen-bond donor at all.

**Verdict: fail to reject H₀ as stated.** The general claim — methylation
governs donor capacity, which governs the hydrogen bonds formed — holds. The
named mechanism, N7-methyl blocking the bond, does not. Say so; it is a
cleaner result than a hedge.

---

## 4. Caveats that must appear in Methods

1. **The contact test is geometric and has no angle term.** A hydrogen bond
   here is a donor–acceptor heavy-atom pair within 3.5 Å. Donors are
   identified from the polar hydrogen PDBQT keeps as type `HD`, so
   acceptor–acceptor pairs are correctly excluded — but there is still no
   D–H···A angle check. The test is more permissive than PLIP. State this.
   (This fixed a real bug: the script originally counted any ligand N or O
   within 3.5 Å of ND2 or OD1, which includes acceptor–acceptor pairs that
   cannot hydrogen bond at all.)
2. **One Vina search per pair, nine modes — not ten seeds.** The
   pre-registered rule asks for 10 seeded runs per pair and an ≥ 8/10
   criterion. As run, each pair is a single search scored on its top in-site
   mode, so the 8/10 clause cannot be evaluated. Either report the protocol as
   executed, or rerun with seeds before quoting the 8/10 form of the rule.
3. **Docking scores are not affinities.** Four ligands differing by one methyl
   group, every gap under 0.40 kcal/mol, against a scoring-function error of
   roughly 2 kcal/mol. H5 is argued from contact geometry for this reason.
4. **No literature Ki correlation is used.** No published study reports Ki for
   all four xanthines at both human receptors under one assay;
   `data/ki_literature.csv` records what was found with value type, species
   and caveat per row, every row marked `verified=FALSE`, and is used in no
   calculation.
5. **The AlphaFold A₁ model is protocol-sensitive.** Under `primary` (16 Å box)
   all four ligands leave the orthosteric site entirely, landing 8.6–8.7 Å from
   the site centre in a surface groove. Under `focused` (12 Å) three of four
   come back into the site. Report the box size with the result; do not present
   the A₁ AlphaFold numbers without it.
6. **One claim from the project's citation table did not survive checking.**
   "2 H-bonds to N254/N253 6.55" is true of the A₁ co-crystal ligand (8K8:
   OD1–N15 2.75 Å, ND2–O28 2.85 Å) but **not** of caffeine in 5MZP, which
   makes one (ND2–O11 2.89 Å; next nearest 3.88 Å). The reason is chemistry,
   not crystallography.

---

## 5. Validation gate — read this before any result

The redocking control is the gate. If a crystal structure's own ligand does not
come back within about 2 Å of where crystallography put it, the setup is wrong
and nothing downstream should be reported.

| Protocol | 5N2S / 8K8 (A₁) | 5MZP / caffeine (A₂ₐ) |
| --- | --- | --- |
| `focused`, 12 Å | 0.879 Å ✓ | 0.825 Å ✓ |
| `primary`, 16 Å | 1.997 Å — passes by 3 mÅ | 0.789 Å ✓ |

That near-miss at 16 Å is the second reason `focused` is the protocol to
report.

---

## 6. Two traps in the input structures

Both are handled by `02c_renumber.py`, and both are silent failures if it is
skipped:

1. **5N2S is numbered with a −1105 offset.** Canonical Asn254 (6.55) is
   residue **1359** in the file. Addressing residue 254 directly lands on a
   leucine and yields a confident, wrong hydrogen-bond distance.
2. **Both crystal files carry a BRIL (cytochrome b562) fusion in the same
   chain as the receptor** — residues 1002–1104 of 5N2S, 1001–1106 of 5MZP.
   They align to the receptor sequence at 15–19% identity against 96–98% for
   genuine receptor blocks, and are dropped on that basis.

After renumbering, all key residues resolve in all four structures: **A₁**
Asn254 (6.55), Phe171 (45.52), Leu250 — **A₂ₐ** Asn253, Phe168, Leu249.

### One observation worth reporting

Caffeine in 5MZP is modelled in **two alternate orientations** (altloc A at
0.55 occupancy, altloc B at 0.45) — the flipped binding mode Doré et al. 2011
described, present directly in the structure. For H4 the question is not which
orientation is correct but whether the conserved core contacts survive both,
which is the stronger form of the hypothesis.

---

## 7. Input structures

| What | Receptor | Ligand | Resolution | Source |
| --- | --- | --- | --- | --- |
| AlphaFold model | A₁ | — | — | https://alphafold.ebi.ac.uk/entry/P30542 |
| AlphaFold model | A₂ₐ | — | — | https://alphafold.ebi.ac.uk/entry/P29274 |
| 5N2S | A₁ | PSB36-like (`8K8`) | 3.3 Å | https://www.rcsb.org/structure/5N2S |
| 5MZP | A₂ₐ | caffeine (`CFF`) | 2.1 Å | https://www.rcsb.org/structure/5MZP |

Put the raw downloads in `data\receptors\raw\` as `.pdb`. Receptor, ligand and
resolution above were each read out of the downloaded file headers, not assumed
from the file names — which corrected one thing: **5MZP is the A₂ₐ structure**,
and its bound ligand is caffeine itself, which makes it the ideal redocking
control for this study.

---

## 8. Out of scope

**H1, H2 and H3 are not covered here** — they are teammates' work. The
AlphaFold-versus-crystal backbone RMSDs that appear in
`results/receptor_map.json` (A₁ 1.24 Å over 273 Cα, A₂ₐ 0.47 Å over 285 Cα)
are a by-product of transferring box centres between structures, **not** an H1
analysis. Don't present them as one.
