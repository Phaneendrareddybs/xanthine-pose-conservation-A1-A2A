"""
The pipeline, explained for a reader who did not run it.

A dashboard of results answers "what came out". A reader who has not seen the
work also needs "how", and in what order, and which step is allowed to stop
the others. This module draws that: one flow from the input structures to the
two hypotheses, with the validation gate marked, because the gate is what
makes the rest worth reading.
"""

STEPS = [
    dict(
        n="1", title="Input",
        what="Four receptor structures and four ligands.",
        detail="A1 and A2A, each as an AlphaFold model and an X-ray structure. "
               "The ligands are built from canonical SMILES, not downloaded, "
               "so all four go through one identical preparation.",
        out="4 structures · 4 ligands",
    ),
    dict(
        n="2", title="Prepare",
        what="Make the files comparable before anything is measured.",
        detail="Waters, ions and co-crystal ligands stripped. BRIL fusion "
               "proteins removed by sequence identity. Crystal structures "
               "renumbered to canonical UniProt positions, so Asn 6.55 means "
               "the same residue in every file.",
        out="clean receptors in one numbering",
    ),
    dict(
        n="3", title="Validate", gate=True,
        what="Redock a ligand whose answer is already known.",
        detail="Each co-crystallised ligand is docked back into its own "
               "structure and compared with the crystal pose. Under 2 Å means "
               "the setup reproduces a known answer. This runs before the "
               "production docking, and if it fails nothing downstream is "
               "reported.",
        out="A1 0.88 Å · A2A 0.82 Å",
    ),
    dict(
        n="4", title="Dock",
        what="Every ligand into every structure, identical settings.",
        detail="AutoDock Vina, exhaustiveness 32, nine modes, fixed seed, box "
               "centred on the orthosteric site. Two box sizes were run in "
               "full; the one quoted was chosen on the validation step, not "
               "on the result.",
        out="16 runs × 9 poses",
    ),
]

BRANCHES = [
    dict(
        tag="H4", title="Is the pose conserved?",
        kind="geometry",
        what="Measure three contacts on the best in-site pose of every run.",
        steps=[
            "Hydrogen bond to Asn 6.55 — heavy-atom distance under 3.5 Å",
            "π-stack with Phe 45.52 — ring centroids under 5.0 Å and planes "
            "within 30° of parallel",
            "Packing against the leucine — closest approach under 4.5 Å",
        ],
        answer="Answered with distances and angles. A docking score says "
               "nothing about which contact was made, so none is used here.",
        result="The aromatic sandwich holds in every in-site pose. The "
               "hydrogen bond does not.",
    ),
    dict(
        tag="H5", title="Does methylation set binding strength?",
        kind="chemistry",
        what="Test whether which ring nitrogen is left free changes how well "
             "the pose is anchored.",
        steps=[
            "Read each ligand's free N–H position off its structure, giving "
            "its donor capacity",
            "Count the hydrogen bonds to Asn 6.55 that step 4 measured, "
            "grouped by that position",
            "Check whether the docking score can resolve the same thing, and "
            "report honestly that it cannot",
        ],
        answer="Answered by contact counts, not by score and not by a "
               "correlation against mismatched literature assays.",
        result="Position-specific and supported: N1 free anchors best, then "
               "N7, while N3 free does no better than caffeine's none.",
    ),
]


def process_html(dark=False):
    """The pipeline as a standalone HTML document for a component iframe."""
    fg = "#E6E6E6" if dark else "#1A2238"
    dim = "rgba(230,230,230,0.70)" if dark else "#53607D"
    faint = "rgba(230,230,230,0.45)" if dark else "#8A94AC"
    line = "rgba(230,230,230,0.28)" if dark else "#D4DAE4"
    panel = "rgba(255,255,255,0.05)" if dark else "#F7F9FC"
    gate = "#C2410C"
    h4c = "#1565C0"
    h5c = "#0E7C66"

    def step(s):
        accent = gate if s.get("gate") else ("#4A9BE8" if not dark else "#6FA8FF")
        badge = ('<span style="display:inline-block;font-size:11px;'
                 f'letter-spacing:.08em;color:{gate};border:1px solid {gate};'
                 'border-radius:999px;padding:1px 8px;margin-left:8px">'
                 'QUALITY GATE</span>') if s.get("gate") else ""
        return f"""
<div style="display:flex;gap:14px;align-items:flex-start">
  <div style="flex:0 0 34px;height:34px;border-radius:50%;
       border:2px solid {accent};color:{accent};display:flex;
       align-items:center;justify-content:center;font-weight:600;
       font-size:14px">{s['n']}</div>
  <div style="flex:1;min-width:0">
    <div style="font-weight:600;font-size:15px;color:{fg}">{s['title']}{badge}</div>
    <div style="font-size:13.5px;color:{fg};margin-top:3px">{s['what']}</div>
    <div style="font-size:12.5px;color:{dim};margin-top:5px;line-height:1.5">{s['detail']}</div>
    <div style="font-size:11.5px;color:{accent};margin-top:7px;
         font-weight:600;letter-spacing:.03em">{s['out']}</div>
  </div>
</div>"""

    def branch(b):
        col = h4c if b["tag"] == "H4" else h5c
        items = "".join(
            f'<li style="margin:0 0 6px 0">{x}</li>' for x in b["steps"])
        return f"""
<div style="flex:1;min-width:280px;border:1px solid {line};border-radius:12px;
     background:{panel};padding:18px 20px">
  <div style="display:flex;align-items:baseline;gap:10px">
    <span style="font-weight:700;font-size:18px;color:{col}">{b['tag']}</span>
    <span style="font-weight:600;font-size:15px;color:{fg}">{b['title']}</span>
  </div>
  <div style="font-size:13px;color:{fg};margin-top:8px">{b['what']}</div>
  <ol style="font-size:12.5px;color:{dim};margin:10px 0 0 0;padding-left:20px;
       line-height:1.5">{items}</ol>
  <div style="font-size:12.5px;color:{dim};margin-top:12px;
       border-top:1px solid {line};padding-top:10px;line-height:1.5">
    {b['answer']}</div>
  <div style="font-size:13px;color:{col};margin-top:10px;font-weight:600;
       line-height:1.45">{b['result']}</div>
</div>"""

    arrow = (f'<div style="height:16px;border-left:2px dashed {line};'
             'margin:4px 0 4px 16px"></div>')

    return f"""<!doctype html><html><head><meta charset="utf-8">
<style>html,body{{margin:0;padding:0;background:transparent;
 font-family:system-ui,-apple-system,"Segoe UI",sans-serif}}</style>
</head><body>
<div style="display:flex;flex-direction:column;gap:0;max-width:980px;margin:0 auto">
  <div style="font-size:11px;letter-spacing:.1em;color:{faint};
       font-weight:600;margin-bottom:12px">FROM STRUCTURES TO AN ANSWER</div>
  {arrow.join(step(s) for s in STEPS)}
  <div style="height:18px;border-left:2px dashed {line};
       margin:6px 0 6px 16px"></div>
  <div style="font-size:11px;letter-spacing:.1em;color:{faint};
       font-weight:600;margin:0 0 10px 0">THE SAME POSES ANSWER TWO
       DIFFERENT QUESTIONS</div>
  <div style="display:flex;gap:16px;flex-wrap:wrap">
    {"".join(branch(b) for b in BRANCHES)}
  </div>
</div>
</body></html>"""


READING_GUIDE = [
    ("Start with the control",
     "If the redocking RMSD were above 2 Å, every other number on this page "
     "would be describing a setup that cannot reproduce a known answer. It is "
     "the first thing to check and the first thing shown."),
    ("Then the criterion breakdown",
     "H4 is not one yes-or-no. Three contacts are measured separately, and "
     "they do not behave the same way. The breakdown is the result; the "
     "all-three count on its own hides it."),
    ("Treat off-site runs separately",
     "A run where docking never reached the pocket is a failure of the "
     "search, not evidence about the binding pose. Those are called out "
     "apart from poses that sit correctly but miss a contact."),
    ("H5 is answered by counting contacts, not by correlating scores",
     "No published study reports Ki for all four xanthines at both human "
     "receptors under one assay, so no correlation is claimed — one built "
     "from four mismatched assays would look like a result and be worth "
     "nothing. H5 is tested instead on the hydrogen bonds each methylation "
     "pattern actually forms, which this project measured itself."),
]
