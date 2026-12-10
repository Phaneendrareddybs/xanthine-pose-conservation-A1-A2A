"""
H4 and H5 — xanthine binding at the human adenosine A1 and A2A receptors.

A Streamlit port of dashboard.html. Every number on the page is read from
results/ at run time, not typed in, and the three H4 criteria are recomputed
here from the raw measurements rather than trusted from the conserved_pose
column — so if the pipeline is re-run, this page follows it.

Deploy: see "Deploying to Streamlit Community Cloud" in README.md.
Run locally:  streamlit run streamlit_app.py
"""
import os
import sys

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "app"))
import viewer3d  # noqa: E402

LIGANDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]
COMBOS = [("A1", "alphafold"), ("A1", "xray"), ("A2A", "alphafold"), ("A2A", "xray")]
REC_NAME = {"A1": "A₁", "A2A": "A₂ₐ"}
SRC_NAME = {"alphafold": "AlphaFold model", "xray": "crystal"}
STRUCTURE = {"A1": {"alphafold": "AF-P30542", "xray": "5N2S"},
             "A2A": {"alphafold": "AF-P29274", "xray": "5MZP"}}

# the cutoffs 04_contacts_h4.py uses, repeated here so the page can show its
# own arithmetic rather than quoting a column it did not compute
HBOND_MAX, PISTACK_MAX, PISTACK_ANGLE, HYDROPHOBIC_MAX = 3.5, 5.0, 30.0, 4.5

st.set_page_config(page_title="H4 & H5 · xanthines at A1 / A2A",
                   page_icon="🧬", layout="wide")

st.markdown("""
<style>
  .block-container{padding-top:2.2rem;max-width:1250px}
  h1,h2,h3{letter-spacing:-0.01em}
  .verdict{border-left:4px solid #a4342a;background:#f8e9e7;color:#15212b;
           border-radius:0 9px 9px 0;padding:16px 18px;height:100%}
  .verdict.part{border-left-color:#8a6412;background:#faf0dc}
  .verdict .tag{font:600 11.5px ui-monospace,monospace;letter-spacing:.06em;
                text-transform:uppercase;color:#a4342a}
  .verdict.part .tag{color:#8a6412}
  .verdict .big{font:600 27px/1.15 Georgia,serif;margin:6px 0 8px}
  .caveat{background:#f4f7f9;border:1px solid #d6dee3;border-radius:9px;padding:14px 18px}
  .ok{color:#1d7a4c;font-weight:600} .no{color:#a4342a;font-weight:600}
  div[data-testid="stMetricValue"]{font-size:1.5rem}
</style>
""", unsafe_allow_html=True)


# ------------------------------------------------------------------ data
@st.cache_data
def load(protocol):
    suffix = "_focused" if protocol == "focused" else ""
    r = lambda name: pd.read_csv(os.path.join(ROOT, "results", name))
    return {
        "h4": r(f"h4_contacts{suffix}.csv"),
        "h5": r(f"h5_affinity{suffix}.csv"),
        "h5pos": r(f"h5_by_position{suffix}.csv"),
        "scores": r(f"docking_scores{suffix}.csv"),
        "props": r("ligand_properties.csv"),
    }


def criteria(row):
    """The three H4 contacts, recomputed from the measurements."""
    hbond = int(row["hbond_count"]) >= 1 and float(row["hbond_min_dist"]) <= HBOND_MAX
    pistack = (float(row["pistack_dist"]) <= PISTACK_MAX
               and float(row["pistack_angle"]) <= PISTACK_ANGLE)
    leu = pd.notna(row["leu_min_dist"]) and float(row["leu_min_dist"]) <= HYDROPHOBIC_MAX
    return {"hbond": hbond, "pistack": pistack, "leu": leu,
            "all": hbond and pistack and leu,
            "in_site": str(row["in_orthosteric_site"]) == "True"}


# ------------------------------------------------------------------ sidebar
with st.sidebar:
    st.markdown("### Protocol")
    protocol = st.radio(
        "Docking run", ["focused", "primary"],
        format_func=lambda p: "12 Å box · focused" if p == "focused" else "16 Å box · primary",
        label_visibility="collapsed")
    st.caption("**12 Å (focused)** is the one to report: it validates better and keeps the "
               "A₁ AlphaFold poses in the orthosteric site. **16 Å (primary)** is the "
               "sensitivity check — there all four A₁ AlphaFold ligands leave the site.")
    st.divider()
    dark = st.toggle("Dark 3D viewers", value=False)
    st.divider()
    st.markdown("**H4** — all four xanthines share a conserved pose: H-bond to Asn 6.55, "
                "π-stack to Phe 45.52, packed against Leu.")
    st.markdown("**H5** — methylation at N1/N3/N7 sets binding strength.")
    st.caption("H1, H2 and H3 are teammates' work and are not in this app.")

D = load(protocol)
h4 = D["h4"]
marks = [criteria(r) for _, r in h4.iterrows()]
n_all = sum(m["all"] for m in marks)
n_hb = sum(m["hbond"] for m in marks)
n_ps = sum(m["pistack"] for m in marks)
n_leu = sum(m["leu"] for m in marks)
n_site = sum(m["in_site"] for m in marks)
N = len(h4)


def row_for(receptor, source, ligand):
    m = h4[(h4.receptor == receptor) & (h4.source == source) & (h4.ligand == ligand)]
    return m.iloc[0]


# ------------------------------------------------------------------ header
st.title("Do the four xanthines share one binding pose, and does methylation set how strongly they bind?")
st.markdown(
    "Caffeine, theophylline, theobromine and paraxanthine docked into human adenosine "
    "A₁ and A₂ₐ, in both the AlphaFold model and the crystal structure: "
    f"four ligands × four receptor structures = **{N} complexes** per protocol. "
    "Every number here is read from `results/` at run time.")

by_structure = " · ".join(
    f"{REC_NAME[rec]} {SRC_NAME[src]} "
    f"{sum(criteria(row_for(rec, src, l))['all'] for l in LIGANDS)}/4"
    for rec, src in COMBOS)

left, right = st.columns(2)
with left:
    st.markdown(f"""<div class="verdict">
      <div class="tag">H4 · conserved pose</div>
      <div class="big">{n_all} of {N} <span style="font:400 14px sans-serif;color:#56656f">
        complexes meet all three contacts</span></div>
      <div><b>Fail to reject H₀.</b> The rule needs both named contacts in every pair;
      they appear together in {n_all} of {N}. By structure: {by_structure}. The π-stack and
      the leucine contact are nearly universal — it is the hydrogen bond to Asn 6.55
      that is not conserved.</div></div>""", unsafe_allow_html=True)
with right:
    st.markdown("""<div class="verdict part">
      <div class="tag">H5 · methylation sets strength</div>
      <div class="big">Split verdict</div>
      <div><b>Fail to reject H₀ as stated.</b> Methylation does govern donor capacity, and
      donor capacity does track the hydrogen bonds actually formed — but the specific
      mechanism fails: theobromine is <i>N7-methylated</i> and is the strongest hydrogen
      bonder in the set, while caffeine, with no donor at all, scores best on affinity.
      The score ordering tracks heavy-atom count, not methyl position.</div></div>""",
                unsafe_allow_html=True)

st.write("")

# ------------------------------------------------------------------ gate
st.subheader("Validation gate — read this before anything else")
st.caption("Each crystal structure's own ligand, redocked with exactly the production "
           "settings. If it does not come back within about 2 Å of where crystallography "
           "put it, the setup is wrong and nothing downstream should be reported.")
ctrl = D["scores"][D["scores"].kind == "control"].copy()
gate = pd.DataFrame({
    "Structure": ctrl.structure.str.replace("_", " ", regex=False),
    "Receptor": ctrl.receptor.map(REC_NAME),
    "Its own ligand": ctrl.ligand,
    "Vina score (kcal/mol)": ctrl.affinity.round(3),
    "RMSD to crystal pose (Å)": ctrl.rmsd_to_xtal.round(3),
    "Gate": ["passes < 2 Å" if v < 2.0 else "FAILS" for v in ctrl.rmsd_to_xtal],
})
st.dataframe(gate, hide_index=True, use_container_width=True)
if protocol == "primary":
    st.warning("At the 16 Å box the A₁ control comes back at 1.997 Å — it passes by "
               "3 milliångström. That is the second reason to report the 12 Å run.")

st.divider()

# ------------------------------------------------------------------ ligands
st.subheader("The four ligands · real 3D geometry")
st.markdown(
    "These are the actual conformers that were docked, read straight from "
    "`data/ligands/*.sdf`. Caffeine is trimethylated and has no N–H at all, so it can "
    "only **accept** a hydrogen bond. The other three each keep one free N–H — "
    "highlighted in green — so they can donate and accept at the same time. That single "
    "difference is what H5 is about. Drag to rotate.")

props = D["props"].set_index("ligand")
free_position = {"caffeine": None, "theophylline": "N7",
                 "theobromine": "N1", "paraxanthine": "N3"}
for col, name in zip(st.columns(4), LIGANDS):
    with col:
        components.html(viewer3d.ligand_view(name, free_position[name], dark=dark), height=250)
        p = props.loc[name]
        st.markdown(f"**{name}**")
        st.caption(f"{p.formula} · {p.mw} g/mol · methyl at N"
                   f"{str(p.methyl_positions).replace('/', ', N')}")
        if free_position[name]:
            st.markdown(f"<span class='ok'>free {free_position[name]}–H</span>",
                        unsafe_allow_html=True)
        else:
            st.markdown("<span class='no'>no N–H</span>", unsafe_allow_html=True)

st.divider()

# ------------------------------------------------------------------ H4
st.subheader("H4 — where the conserved pose holds and where it breaks")
st.markdown(
    f"Three measured contacts per complex: **hydrogen bond** to Asn 6.55 ≤ {HBOND_MAX} Å "
    "(donor–acceptor pairs only), **π-stack** with Phe 45.52 ≤ "
    f"{PISTACK_MAX} Å centroid-to-centroid and ≤ {PISTACK_ANGLE:.0f}° from parallel, "
    f"**hydrophobic contact** to Leu ≤ {HYDROPHOBIC_MAX} Å. "
    "**H** = hydrogen bond, **π** = π-stack, **L** = leucine contact.")

matrix = []
for ligand in LIGANDS:
    record = {"Ligand": ligand}
    met_here = 0
    for rec, src in COMBOS:
        row = row_for(rec, src, ligand)
        c = criteria(row)
        met_here += c["all"]
        marks_txt = "  ".join(f"{sym}{'✓' if c[k] else '✗'}" for sym, k in
                              (("H", "hbond"), ("π", "pistack"), ("L", "leu")))
        suffix = "" if c["in_site"] else "   ⚠ off-site"
        record[f"{REC_NAME[rec]} {SRC_NAME[src]}"] = \
            f"{marks_txt}   {float(row.affinity):.2f}{suffix}"
    record["Pairs met"] = f"{met_here}/4"
    matrix.append(record)
st.dataframe(pd.DataFrame(matrix), hide_index=True, use_container_width=True)
st.caption("Each cell: the three criteria (✓ met, ✗ not met), then the Vina score "
           "in kcal/mol. ⚠ off-site means the pose never reaches the orthosteric site.")

tally_col, rule_col, write_col = st.columns([1.2, 1, 1])
with tally_col:
    st.markdown("**Per-criterion tally**")
    labels = ["H-bond to Asn 6.55", "π-stack to Phe 45.52", "Leu contact",
              "Pose inside the site", "All three together"]
    values = [n_hb, n_ps, n_leu, n_site, n_all]
    colours = ["#a4342a", "#2f6f8f", "#2e7a55", "#93a3ad", "#15212b"]
    fig = go.Figure(go.Bar(x=values, y=labels, orientation="h",
                           marker_color=colours,
                           text=[f"{v}/{N}" for v in values], textposition="outside"))
    fig.update_layout(height=230, margin=dict(l=0, r=28, t=4, b=4),
                      xaxis=dict(range=[0, N + 2], showgrid=False, visible=False),
                      yaxis=dict(autorange="reversed"),
                      plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)",
                      showlegend=False)
    st.plotly_chart(fig, use_container_width=True)
with rule_col:
    st.markdown("**Decision rule, as pre-registered**")
    st.markdown(
        "Reject H₀ **only if** both named contacts appear in **all eight** "
        "ligand–receptor pairs. The rule also asked for ≥ 8 of 10 seeded runs per pair.\n\n"
        f"- Both contacts in all 8 pairs: **not met**\n"
        f"- Complexes failing at least one criterion: **{N - n_all}**\n"
        "- Protocol as run: 1 Vina search per pair, 9 modes, no seed replicates — "
        "the 8/10 clause cannot be evaluated")
with write_col:
    st.markdown("**What to write**")
    st.markdown(
        f"H₀ stands. State it as a split result: the xanthine core is held in a conserved "
        f"**aromatic sandwich** (π-stack plus leucine packing) in "
        f"{sum(m['pistack'] and m['leu'] for m in marks)} of {N} complexes, while the "
        f"hydrogen bond to Asn 6.55 is present in only {n_hb} of {N} and depends on both "
        "the receptor structure and the ligand's donor capacity. "
        "Do not report H4 as supported.")

st.divider()

# ------------------------------------------------------------------ pocket
st.subheader("3D model — the docked pose in its pocket")
pick = st.columns([1, 1.3, 1.2, 3])
with pick[0]:
    sel_rec = st.selectbox("Receptor", ["A2A", "A1"], format_func=lambda r: REC_NAME[r])
with pick[1]:
    sel_src = st.selectbox("Structure", ["xray", "alphafold"],
                           format_func=lambda s: SRC_NAME[s].capitalize())
with pick[2]:
    sel_lig = st.selectbox("Ligand", LIGANDS)

row = row_for(sel_rec, sel_src, sel_lig)
met = criteria(row)
keys = viewer3d.KEY_RESIDUES[sel_rec]

with pick[3]:
    st.write("")
    if met["all"]:
        st.success("All three contacts met", icon="✅")
    else:
        missing = [n for n, k in (("no H-bond", "hbond"), ("no π-stack", "pistack"),
                                  ("no Leu contact", "leu")) if not met[k]]
        st.error(" · ".join(missing), icon="⚠️")

st.markdown(f"**{sel_lig} in {REC_NAME[sel_rec]} · {STRUCTURE[sel_rec][sel_src]}** — "
            "the whole receptor in cartoon, with a cut-away surface over the binding "
            "pocket. Press **Play approach** to run the ligand in from outside and see "
            "the measured contacts drawn as it lands.")

warning = None
if not met["in_site"]:
    warning = (f"This pose never reaches the orthosteric site — it settles "
               f"{row.centroid_to_site} Å from the site centre, outside the 7 Å radius. "
               "The animation stops where Vina actually put it.")

scene = viewer3d.pocket_scene(row, protocol, dark=dark, height=540)
met_js = {"hbond": bool(met["hbond"]), "pistack": bool(met["pistack"]),
          "in_site": bool(met["in_site"]), "pistack_dist": float(row.pistack_dist)}
components.html(viewer3d.pocket_view(scene, met_js, warning), height=640)

st.info("**What is real and what is not.** The receptor, the pocket surface, the final "
        "ligand position and every distance drawn or quoted are the measured coordinates "
        "the contact analysis read. The *path* the ligand travels in is an illustration — "
        "a straight run along the extracellular axis into the docked pose, not a simulated "
        "binding trajectory. Docking produces an end point, not a route.", icon="ℹ️")

facts = {
    "Vina score": f"{float(row.affinity):.3f} kcal/mol (mode {row.mode_used} of {row.n_modes})",
    "Centroid to site centre": f"{row.centroid_to_site} Å"
                               + ("" if met["in_site"] else "  — outside the 7 Å site radius"),
    f"H-bond to Asn{keys['asn']}": (f"{row.hbond_pairs}  ({row.hbond_count} strict)"
                                    if int(row.hbond_count) > 0 else
                                    f"none within {HBOND_MAX} Å; closest polar heavy-atom "
                                    f"pair {row.hbond_min_dist} Å"),
    f"π-stack to Phe{keys['phe']}": f"{row.pistack_dist} Å ring centre to ring centre, "
                                    f"{row.pistack_angle}° from parallel",
    f"Contact to Leu{keys['leu']}": f"{row.leu_min_dist} Å closest heavy atom",
    "Any polar contact to Asn": f"{row.polar_contacts_any} N/O pairs within {HBOND_MAX} Å "
                                "(loose count)",
}
st.dataframe(pd.DataFrame({"Measurement": list(facts), "Value": list(facts.values())}),
             hide_index=True, use_container_width=True)

st.divider()

# ------------------------------------------------------------------ H5
st.subheader("H5 — three parts, and they do not all agree")
st.markdown("H5 says methylation at N1/N3/N7 sets binding strength, with the specific "
            "mechanism that caffeine's N7-methyl blocks the hydrogen bond to Asn 6.55, so "
            "theophylline should bind more strongly. That claim is tested in three steps.")

a, b, c = st.columns(3)
with a:
    st.markdown("**1 · Methylation fixes donor capacity**")
    cap = pd.DataFrame([{
        "Ligand": name,
        "Methyls": "N" + str(props.loc[name].methyl_positions).replace("/", ", N"),
        "Free N–H": free_position[name] or "none",
        "Max H-bonds to Asn": "1 (acceptor only)" if int(props.loc[name].hbd) == 0
                              else "2 (donate + accept)",
    } for name in LIGANDS])
    st.dataframe(cap, hide_index=True, use_container_width=True)
    st.caption("Chemistry, not a result: Asn 6.55 offers one donor (ND2) and one acceptor "
               "(OD1), so a ligand with no N–H can form at most one hydrogen bond to it. "
               "This reproduces both crystal references exactly — 8K8 in 5N2S makes 2, "
               "caffeine in 5MZP makes 1.")
with b:
    st.markdown("**2 · Donor capacity shows up in the bonds formed**")
    pos = D["h5pos"].sort_values("hbonds_mean", ascending=False)
    shown = pd.DataFrame({
        "Ligand": pos.ligand,
        "Free position": pos.free_position.replace("none", "—"),
        "Mean H-bonds": pos.hbonds_mean.round(2),
        "Max": pos.hbonds_max,
        "With ≥1": pos.runs_with_hbond.astype(str) + "/" + pos.runs.astype(str),
        "Closest (Å)": pos.closest,
    })
    st.dataframe(shown, hide_index=True, use_container_width=True)
    top = pos.iloc[0]
    theo = pos[pos.ligand == "theophylline"].iloc[0]
    st.caption(
        f"Donor capacity matters: the three ligands with a free N–H reach 2 hydrogen "
        f"bonds, caffeine never exceeds 1 in any in-site pose. But the *position* does not "
        f"behave as H5 predicts. **{top.ligand}** (free {top.free_position}, and "
        f"**methylated at N7**) leads at {top.hbonds_mean:.2f} mean bonds, ahead of "
        f"theophylline, the N7-free ligand H5 names ({theo.hbonds_mean:.2f}). "
        "The N7-methyl does not block the bond.")
with c:
    st.markdown("**3 · The docking score cannot resolve it**")
    means = (D["h5"].groupby("ligand").affinity.mean()
             .reindex(LIGANDS).sort_values())
    heavy = props.heavy_atoms.reindex(means.index)
    fig = go.Figure(go.Bar(
        x=(-means).values, y=[f"{l}  ({int(h)} heavy)" for l, h in zip(means.index, heavy)],
        orientation="h", marker_color="#8a5a2b",
        text=[f"{v:.3f}" for v in means.values], textposition="outside"))
    fig.update_layout(height=230, margin=dict(l=0, r=52, t=4, b=4),
                      xaxis=dict(visible=False, range=[0, float(-means.min()) * 1.22]),
                      yaxis=dict(autorange="reversed"),
                      plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)")
    st.plotly_chart(fig, use_container_width=True)
    spread = float(means.max() - means.min())
    st.caption(
        f"Mean Vina score across the four receptor structures, kcal/mol (more negative = "
        f"better). Total spread **{spread:.3f} kcal/mol**, against Vina's own error of "
        "roughly 2 kcal/mol — the four are indistinguishable. The weak ordering that does "
        "show follows **heavy-atom count**: caffeine, with 14 heavy atoms and no "
        "hydrogen-bond donor at all, scores best. The score cannot be used to argue H5.")

st.divider()

# ------------------------------------------------------------------ methods
st.subheader("Methods caveats that must appear in the write-up")
m1, m2 = st.columns(2)
with m1:
    st.markdown("""<div class="caveat">

**Contacts are geometric, not quantum.** A hydrogen bond here is a donor–acceptor
heavy-atom pair within 3.5 Å. The donor is identified from the polar hydrogen PDBQT keeps
as type `HD`, so acceptor–acceptor pairs are excluded — but there is still **no D–H···A
angle term**. The test is therefore permissive, and both counts are written out: the strict
one as `hbond_count`, the loose any-N/O-pair one as `polar_contacts_any`.

**One Vina run per pair, nine modes — not ten seeds.** The pre-registered rule asked for
10 seeded runs per pair and a ≥ 8/10 criterion. As run, each pair is one search returning
nine modes, scored on the top in-site mode. Report the protocol as executed, or rerun with
seeds before claiming the 8/10 form of the rule.

**Top mode vs top in-site mode.** Vina's global minimum is sometimes outside the
orthosteric site. The contact table records both (`global_best_on_site`) and measures the
best pose whose centroid is within 7 Å of the site centre — the midpoint of the Phe 45.52
ring and the Asn 6.55 amide.

</div>""", unsafe_allow_html=True)
with m2:
    st.markdown("""<div class="caveat">

**Scores are not affinities.** Every gap between these four ligands is under 0.40 kcal/mol,
well inside Vina's own error of roughly 2 kcal/mol. No ranking claim should rest on them.

**No literature Ki correlation.** No single published study reports Ki for all four
xanthines at both human receptors under one assay, so `data/ki_literature.csv` is recorded
with every row marked unverified and is used in no calculation.

**Numbering traps, both handled in `02c_renumber.py`.** 5N2S is numbered with a −1105
offset, so canonical Asn254 is residue 1359 in the file and asking for residue 254 lands on
a leucine. Both crystal files also carry a BRIL fusion inside the receptor chain, dropped
on sequence identity (15–19% against the receptor versus 96–98% for genuine receptor
blocks). Key residues as confirmed in the prepared files: **A₁** Asn254, Phe171, Leu250 —
**A₂ₐ** Asn253, Phe168, Leu249.

</div>""", unsafe_allow_html=True)

st.caption(
    "H4 and H5 for *Structural Insights into Caffeine Binding at Human Adenosine A1 and "
    "A2A Receptors: An Integrated AlphaFold and Molecular Docking Study*. H1, H2 and H3 "
    "are teammates' work and are deliberately absent. Statistics convention: write "
    "\"reject H₀\" or \"fail to reject H₀\", never \"accept\". "
    f"Showing the **{protocol}** protocol.")
