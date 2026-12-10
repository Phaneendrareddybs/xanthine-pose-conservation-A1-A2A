"""
Xanthine binding at adenosine A1 / A2A receptors - H4 and H5 results explorer.

Reads the pipeline's output files; computes nothing it cannot show the
provenance of. If results are missing the app says which script produces
them instead of rendering an empty page.
"""
import os
import sys
import json
import glob

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pose3d import (pose_figure, membrane_frame, membrane_figure,  # noqa: E402
                    RECEPTOR_COLORS, receptor_palette)
from neuro import RECEPTOR_BIOLOGY, SOURCES, diagram_html  # noqa: E402
from process import process_html, READING_GUIDE  # noqa: E402
from pose3d import MEMBRANE_THICKNESS as MEMBRANE_T  # noqa: E402
from mechanism import mechanism_figure, mechanism_pair_figure  # noqa: E402

AUTODOCK_TO_ELEMENT = {"A": "C", "C": "C", "N": "N", "NA": "N", "O": "O",
                       "OA": "O", "S": "S", "SA": "S", "H": "H", "HD": "H"}


def read_pose_atoms(path, model=1):
    out, cur = [], 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur = int(line.split()[1])
            elif line.startswith(("ATOM", "HETATM")) and cur in (0, model):
                el = AUTODOCK_TO_ELEMENT.get(line[76:79].strip().upper(), "C")
                if el == "H":
                    continue
                out.append(dict(name=line[12:16].strip(), element=el,
                                xyz=np.array([float(line[30:38]),
                                              float(line[38:46]),
                                              float(line[46:54])])))
            elif line.startswith("ENDMDL") and cur == model:
                break
    return out


def read_receptor_atoms(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip() or line[12:16].strip()[:1]
                if el == "H":
                    continue
                out.append(dict(name=line[12:16].strip(), element=el,
                                resname=line[17:20].strip(),
                                resseq=int(line[22:26]),
                                xyz=np.array([float(line[30:38]),
                                              float(line[38:46]),
                                              float(line[46:54])])))
    return out

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
POSES = os.path.join(ROOT, "data", "poses")
REC = os.path.join(ROOT, "data", "receptors")

LIGAND_COLOR = {
    "caffeine": "#E8743B",
    "theophylline": "#1F77B4",
    "theobromine": "#6A9A3A",
    "paraxanthine": "#9467BD",
}

st.set_page_config(page_title="Xanthine binding at A1 / A2A",
                   page_icon="*", layout="wide")


# ---------------------------------------------------------------- loading
@st.cache_data
def load_csv(name):
    path = os.path.join(RESULTS, name)
    return pd.read_csv(path) if os.path.exists(path) else None


@st.cache_data
def load_json(name):
    path = os.path.join(RESULTS, name)
    return json.load(open(path)) if os.path.exists(path) else None


def need(df, name, script):
    if df is None or (hasattr(df, "empty") and df.empty):
        st.warning(f"`results/{name}` not found. Run `{script}` to produce it.")
        return False
    return True


props = load_csv("ligand_properties.csv")
manifest = load_json("structure_manifest.json")
rmap = load_json("receptor_map.json")

# Two docking protocols were run over every ligand-receptor pair: a 16 A box
# (the usual focused-docking rule for a ligand of this size) and a 12 A box.
# Both are shipped so the box choice is visible rather than buried - it
# changes the H4 verdict, and a reader is entitled to see that.
# Focused first, so it is the default: it is the protocol that validates
# better on the redocking control, which is the criterion that was fixed
# before the results were looked at.
PROTOCOLS = {
    "Focused - 12 Å box": "_focused",
    "Primary - 16 Å box": "",
}
_available = {k: v for k, v in PROTOCOLS.items()
              if os.path.exists(os.path.join(RESULTS, f"h4_contacts{v}.csv"))}
if _available:
    with st.sidebar:
        st.markdown("### Docking protocol")
        _choice = st.radio("Search box", list(_available), key="protocol",
                           label_visibility="collapsed")
        st.markdown(
            "".join(
                f"<div style='display:flex;align-items:center;gap:8px;"
                f"margin:2px 0 2px 0'>"
                f"<span style='width:13px;height:13px;border-radius:3px;"
                f"background:{p['main']};display:inline-block'></span>"
                f"<span style='font-size:0.86rem'>{p['name']} receptor</span>"
                f"</div>"
                for p in RECEPTOR_COLORS.values()),
            unsafe_allow_html=True)
        st.caption(
            "The box is centred on the orthosteric site in both cases. "
            "The redocking control validates better under the 12 Å box "
            "(A1 0.88 Å vs 2.00 Å), which is why it is the one to quote - "
            "the control is the pre-specified quality gate, decided "
            "independently of what it does to H4."
        )
    _sfx = _available[_choice]
else:
    _choice, _sfx = "Focused - 12 Å box", "_focused"
scores = load_csv(f"docking_scores{_sfx}.csv")
contacts = load_csv(f"h4_contacts{_sfx}.csv")
# H5 reads the same protocol as H4. These used to come from different runs:
# the H5 table was built from the 16 Å scores while H4 and this page showed
# the 12 Å ones, so the two hypotheses were described from different docking.
affinity = load_csv(f"h5_affinity{_sfx}.csv")
by_position = load_csv(f"h5_by_position{_sfx}.csv")
ki_lit = load_csv("../data/ki_literature.csv")


# ---------------------------------------------------------------- header
st.title("Comparative Structural Insights into the Binding of Caffeine, Theophylline, Theobromine, and Paraxanthine at Human Adenosine A₁ and A₂ᴀ Receptors")
st.caption(
    "An Integrated AlphaFold and Molecular Docking Study · "
    "This dashboard covers hypotheses H4 and H5."
)

tabs = st.tabs([
    "Overview", "How this works", "H4 - conserved pose",
    "H5 - methylation pattern", "3D poses", "Brain & neurons",
    "Methods & provenance",
])




def inline_pose_3d(stem_key, pick_name, key, caption):
    """
    A small interactive pose viewer that can be dropped into any tab.

    The H4 and H5 tabs each need to show the geometry they are arguing about;
    sending the reader to a separate tab to look at it breaks the argument.
    """
    path = os.path.join(POSES, pick_name + ".pdbqt")
    if not (rmap and os.path.exists(path)):
        st.info("Run the docking pipeline to show poses here.")
        return
    stem = None
    for s_, spec in rmap.items():
        if pick_name.startswith(f"{spec['receptor']}_{spec['source']}_"):
            stem = s_
            break
    if stem is None:
        return
    rec_name = rmap[stem]["receptor"]
    keys = ([(254, "Asn254 (6.55)"), (171, "Phe171 (45.52)"), (250, "Leu250")]
            if rec_name == "A1" else
            [(253, "Asn253 (6.55)"), (168, "Phe168 (45.52)"), (249, "Leu249")])
    lig = read_pose_atoms(path, model=1)
    for a in lig:
        a["resname"] = pick_name.split("_")[2]
    rec_atoms = read_receptor_atoms(os.path.join(REC, f"{stem}_clean.pdb"))
    residues, hbonds = {}, []
    for num, label in keys:
        residues[label] = [a for a in rec_atoms if a["resseq"] == num
                           and a["name"] not in ("N", "C", "O")]
    for pa in [a for a in residues[keys[0][1]] if a["name"] in ("ND2", "OD1")]:
        for la in lig:
            if la["element"] in ("N", "O"):
                d = float(np.linalg.norm(pa["xyz"] - la["xyz"]))
                if d <= 3.5:
                    hbonds.append((pa["xyz"], la["xyz"],
                                   f"{pa['name']}\u2013{la['name']}  {d:.2f} \u00c5"))
    st.plotly_chart(
        pose_figure(lig, residues, hbonds,
                    title=pick_name.replace("_", "  \u00b7  "),
                    receptor=rec_name),
        width="stretch", key=key)
    st.caption(caption)

# ---------------------------------------------------------------- process
with tabs[1]:
    st.subheader("What this study does, in order")
    st.markdown(
        "Four methylxanthines differing only in where their methyl groups "
        "sit, docked into two adenosine receptor subtypes. **H4** asks "
        "whether they all bind the same way. **H5** asks whether the methyl "
        "pattern decides how tightly they bind. The same docked poses answer "
        "both, but with different evidence."
    )
    # .streamlit/config.toml pins base = "light", but st.context.theme.type
    # reports the browser's own preference, not the pinned theme — reading it
    # here rendered light-theme text on a light page. The page is light, so
    # the component is too.
    # Both diagrams are capped at 980px wide so their rendered height no
    # longer depends on the window, and the frame is sized to that height.
    # scrolling=True is the safety net: a clipped diagram loses its last row
    # silently, which is how the bottom of this one went missing before.
    # 900 fits the diagram exactly on a normal desktop width, where it
    # renders 847px tall. On a narrow window the text wraps more and it grows
    # past that, so scrolling=True keeps the last row reachable instead of
    # cutting it off silently, which is how it went missing before.
    st.components.v1.html(process_html(dark=False), height=900,
                          scrolling=True)

    st.markdown("##### How to read the rest of this dashboard")
    for _t, _b in READING_GUIDE:
        with st.container(border=True):
            st.markdown(f"**{_t}**")
            st.caption(_b)





# ---------------------------------------------------------------- overview
with tabs[0]:
    st.subheader("The two claims")
    c1, c2 = st.columns(2)
    with c1:
        st.markdown(
            "**H4 - conserved binding pose.** All four xanthines should bind "
            "in one orientation in both receptors: hydrogen-bonded to the "
            "asparagine at 6.55 and sandwiched between the ECL2 phenylalanine "
            "at 45.52 and a leucine on the opposite face. Tested with "
            "distances and angles."
        )
    with c2:
        st.markdown(
            "**H5 - methylation sets binding strength.** Whichever ring "
            "nitrogen is left un-methylated keeps an N-H that can donate to "
            "Asn 6.55; a methyl there blocks it. Tested by counting the "
            "hydrogen bonds each methylation pattern actually forms."
        )

    _mp4 = [f for f in sorted(glob.glob(os.path.join(ROOT, "figures", "*.mp4")))]
    if _mp4:
        vcol, tcol = st.columns([2, 3])
        with vcol:
            st.video(_mp4[0])
        with tcol:
            st.markdown("##### The system in one turn")
            st.markdown(
                "Caffeine bound in the orthosteric pocket of the A\u2082\u1d00 "
                "receptor, rotated through 360\u00b0. The ribbon is the "
                "receptor's own crystal structure (5MZP); the ligand is the "
                "docked pose these results measure, not the crystal copy.\n\n"
                "What to look for: the pocket sits near the top of the "
                "seven-helix bundle, a few \u00e5ngstr\u00f6m below the "
                "outer membrane face, with the ligand buried between the "
                "helices rather than on the surface."
            )
            st.caption(
                "Rendered with `python scripts/06_render_pymol.py "
                "--pose <name> --bg black --movie`. Any pose can be filmed "
                "the same way."
            )
        st.markdown("---")

    if props is not None:
        st.subheader("The four ligands")
        show = props[["ligand", "formula", "mw", "heavy_atoms",
                      "methyl_positions", "hbd", "hba"]].copy()
        # Which ring nitrogen is left free is the descriptor H5 turns on, so
        # it is shown here rather than the single n7_free flag.
        show["free"] = props["methyl_positions"].apply(
            lambda m: "/".join("N" + n for n in ("1", "3", "7")
                               if n not in str(m).split("/")) or "— none —")
        show["ligand"] = show["ligand"].str.capitalize()
        show["methyl_positions"] = "N" + show["methyl_positions"].str.replace(
            "/", ", N", regex=False)
        show = show[["ligand", "formula", "mw", "heavy_atoms",
                     "methyl_positions", "free", "hbd", "hba"]]
        show.columns = ["Ligand", "Formula", "MW", "Heavy atoms",
                        "Methylated at", "Free N–H at", "H-bond donors",
                        "H-bond acceptors"]
        st.dataframe(show, hide_index=True, width="stretch")

    if contacts is not None and not contacts.empty:
        st.subheader("Headline result")
        n_cons = int(contacts["conserved_pose"].sum())
        n_tot = len(contacts)
        m1, m2, m3 = st.columns(3)
        m1.metric("Poses with the conserved contact set", f"{n_cons} / {n_tot}")
        if "pistack_dist" in contacts:
            m2.metric("Median pi-stack distance",
                      f"{contacts['pistack_dist'].median():.2f} Å")
        if "hbond_min_dist" in contacts:
            m3.metric("Median closest H-bond",
                      f"{contacts['hbond_min_dist'].median():.2f} Å")

    if scores is not None and "kind" in scores:
        ctrl = scores[scores["kind"] == "control"]
        if not ctrl.empty and ctrl["rmsd_to_xtal"].notna().any():
            st.subheader("Redocking control")
            st.caption(
                "The co-crystallised ligand docked back into its own structure. "
                "Under 2 Å is the conventional threshold for a setup that "
                "reproduces a known answer; without this check the rest of the "
                "numbers carry no weight."
            )
            cc = ctrl[["structure", "ligand", "affinity", "rmsd_to_xtal"]].copy()
            cc["verdict"] = np.where(cc["rmsd_to_xtal"] < 2.0, "pass", "marginal")
            cc.columns = ["Structure", "Ligand", "Score (kcal/mol)",
                          "RMSD to crystal (Å)", "Verdict"]
            st.dataframe(cc, hide_index=True, width="stretch")
            st.markdown(
                """
**Reading these two controls.** They are not equally demanding, and the
difference matters for how much weight each receptor's results can carry.

The A2A control redocks **caffeine** — one of the four study ligands, rigid,
in a 2.1 Å structure. That is exactly the task the production runs perform, so
it validates the A2A setup directly.

The A1 control redocks `8K8`, a C21N4O3 ligand with flexible alkyl
substituents, into a 3.3 Å structure. A larger flexible ligand in a
lower-resolution structure is a substantially harder docking problem than a
rigid xanthine, so a marginal RMSD here says less about the rigid-ligand runs
than the number alone suggests. It is still a reason to treat the A1 results
as the weaker half of the study, and to say so rather than average the two
controls into one reassuring sentence.
                """
            )


# ---------------------------------------------------------------- H4
with tabs[2]:
    st.subheader("H4 — is the pose conserved?")
    st.markdown(
        "**The question.** All four xanthines share one scaffold and differ "
        "only in where the methyl groups sit. If they bind the same way, "
        "every pose should make the same three contacts in both receptors.\n\n"
        "**How it is answered.** Each contact is measured as a distance or an "
        "angle on the best in-site pose of every run. Docking scores are not "
        "used: a score cannot tell you which contact was made."
    )
    if need(contacts, "h4_contacts.csv", "scripts/04_contacts_h4.py"):
        st.caption(
            "Criteria: at least one heavy-atom H-bond under 3.5 Å to Asn 6.55; "
            "ring-centroid separation under 5.0 Å and ring planes within 30° "
            "of parallel for the Phe 45.52 stack; closest approach to the "
            "leucine under 4.5 Å."
        )

        src = st.radio("Structure source", sorted(contacts["source"].unique()),
                       horizontal=True, key="h4src")
        view = contacts[contacts["source"] == src]

        disp = view[["receptor", "ligand", "affinity", "hbond_count",
                     "hbond_min_dist", "pistack_dist", "pistack_angle",
                     "leu_min_dist", "conserved_pose"]].copy()
        disp.columns = ["Receptor", "Ligand", "Score", "H-bonds",
                        "Closest H-bond (Å)", "Stack dist (Å)", "Stack angle (°)",
                        "Leu contact (Å)", "Conserved"]
        st.dataframe(disp, hide_index=True, width="stretch")

        st.markdown("##### Contact geometry across ligands")
        g1, g2 = st.columns(2)
        with g1:
            fig = px.scatter(
                view, x="pistack_dist", y="pistack_angle", color="ligand",
                symbol="receptor", color_discrete_map=LIGAND_COLOR,
                labels={"pistack_dist": "Ring-centroid distance (Å)",
                        "pistack_angle": "Ring-plane angle (°)"},
                title="Pi-stacking with Phe 45.52",
            )
            fig.add_vrect(x0=3.0, x1=5.0, fillcolor="#2E7D32", opacity=0.07,
                          line_width=0)
            fig.add_hrect(y0=0, y1=30, fillcolor="#2E7D32", opacity=0.07,
                          line_width=0)
            fig.update_traces(marker=dict(size=13, line=dict(width=1, color="white")))
            st.plotly_chart(fig, width="stretch")
        with g2:
            fig = px.bar(
                view.sort_values("hbond_min_dist"), x="ligand", y="hbond_min_dist",
                color="ligand", facet_col="receptor",
                color_discrete_map=LIGAND_COLOR,
                labels={"hbond_min_dist": "Closest H-bond to Asn 6.55 (Å)",
                        "ligand": ""},
                title="Hydrogen bonding to Asn 6.55",
            )
            fig.add_hline(y=3.5, line_dash="dash", line_color="#C62828",
                          annotation_text="H-bond cutoff")
            fig.update_layout(showlegend=False)
            st.plotly_chart(fig, width="stretch")

        ins = view[view["in_orthosteric_site"] == True] if "in_orthosteric_site" in view else view
        if len(ins):
            st.markdown("##### H4 broken down by criterion")
            st.caption(
                "All-or-nothing hides the actual finding, which is that the "
                "three contacts are not equally conserved."
            )
            rows = [
                ("π-stack angle ≤ 30°", int((ins.pistack_angle <= 30).sum()),
                 f"{ins.pistack_angle.median():.1f}°"),
                ("Leu contact ≤ 4.5 Å", int((ins.leu_min_dist <= 4.5).sum()),
                 f"{ins.leu_min_dist.median():.2f} Å"),
                ("π-stack distance ≤ 5.0 Å", int((ins.pistack_dist <= 5.0).sum()),
                 f"{ins.pistack_dist.median():.2f} Å"),
                ("H-bond to Asn 6.55", int((ins.hbond_count > 0).sum()),
                 f"{ins.hbond_min_dist.median():.2f} Å"),
                ("all three together", int(ins.conserved_pose.sum()), "-"),
            ]
            bd = pd.DataFrame(rows, columns=["Criterion",
                                             f"Met (of {len(ins)} in-site poses)",
                                             "Median"])
            bd["Fraction"] = (bd[f"Met (of {len(ins)} in-site poses)"] / len(ins))
            st.dataframe(
                bd, hide_index=True, width="stretch",
                column_config={"Fraction": st.column_config.ProgressColumn(
                    "Fraction", min_value=0.0, max_value=1.0, format="%.0f%%")},
            )
            st.markdown(
                "**What this says.** The aromatic sandwich — the ring-plane "
                "geometry against Phe 45.52 and the packing against the "
                "leucine — is the conserved part, holding in essentially "
                "every in-site pose. The hydrogen bond to Asn 6.55 is not "
                "consistently reproduced. So H4 is supported in its "
                "hydrophobic half and not in its hydrogen-bonding half, and "
                "that split is the result worth reporting, not a failure to "
                "get a clean answer."
            )

        st.markdown("##### The geometry these numbers describe")
        _h4_opts = sorted(
            f"{r.receptor}_{r.source}_{r.ligand}{_sfx}"
            for _, r in view.iterrows()
            if bool(r.get("in_orthosteric_site", True)))
        if _h4_opts:
            _h4_pick = st.selectbox(
                "Pose to inspect", _h4_opts, key="h4pose",
                index=min(len(_h4_opts) - 1,
                          next((i for i, o in enumerate(_h4_opts)
                                if "caffeine" in o and "xray" in o), 0)))
            inline_pose_3d(None, _h4_pick, "h4_3d",
                           "Hover any atom for its residue and element. Dashed "
                           "blue lines are heavy-atom contacts to Asn 6.55 "
                           "under 3.5 Å, labelled with their distance. Drag to "
                           "rotate, scroll to zoom, double-click to reset.")

        failures = view[~view["conserved_pose"].astype(bool)]
        if failures.empty:
            st.success(
                "Every ligand in both receptors satisfies all three contact "
                "criteria under this protocol."
            )
        else:
            # Say WHICH criterion each pose missed. A pose that never reached
            # the pocket and a correctly stacked pose that simply makes no
            # hydrogen bond are different things: the first is a docking
            # failure, the second is the result. Listing them together as
            # "missed a criterion" hides that distinction.
            offsite, partial = [], []
            for _, r in failures.iterrows():
                tag = f"{r['receptor']} / {r['ligand']}"
                if not bool(r.get("in_orthosteric_site", True)):
                    offsite.append(
                        f"**{tag}** — no pose in the orthosteric site across "
                        f"all {int(r.get('n_modes', 9))} modes "
                        f"(closest centroid {r['centroid_to_site']} Å)")
                    continue
                why = []
                if r["hbond_count"] == 0:
                    why.append(f"no H-bond to Asn 6.55 (closest "
                               f"{r['hbond_min_dist']} Å, cutoff 3.5)")
                if r["pistack_dist"] > 5.0:
                    why.append(f"ring centroids {r['pistack_dist']} Å apart "
                               f"(cutoff 5.0)")
                if r["pistack_angle"] > 30:
                    why.append(f"ring planes {r['pistack_angle']}° apart "
                               f"(cutoff 30)")
                if r["leu_min_dist"] > 4.5:
                    why.append(f"leucine {r['leu_min_dist']} Å away "
                               f"(cutoff 4.5)")
                partial.append(f"**{tag}** — " + "; ".join(why))

            if offsite:
                st.error(
                    "**Docking did not reach the pocket** for these runs, so "
                    "their contact numbers describe some other site and are "
                    "not evidence about H4:\n\n- " + "\n- ".join(offsite)
                )
            if partial:
                st.info(
                    "**These poses are in the pocket** but miss a contact. "
                    "Each is a measurement, not a failed run:\n\n- "
                    + "\n- ".join(partial)
                    + "\n\nAlmost all are the hydrogen bond, which is the "
                      "H4 result rather than a problem with it. A pose that "
                      "is flipped but keeps the core contacts is worth "
                      "reporting — check it in the 3D tab before concluding."
                )

        if "notes" in view and view["notes"].fillna("").str.len().sum():
            with st.expander("Measurement notes"):
                for r in view.itertuples():
                    if isinstance(r.notes, str) and r.notes:
                        st.write(f"**{r.receptor} / {r.ligand}** - {r.notes}")


# ---------------------------------------------------------------- H5
with tabs[3]:
    st.subheader("H5 — does methylation at N1/N3/N7 set binding strength?")
    st.markdown(
        "**The hypothesis.** The xanthine ring has three substitutable "
        "nitrogens. Whichever one is *not* methylated keeps its hydrogen and "
        "can donate to Asn 6.55; a methyl there blocks it. So the methylation "
        "pattern should decide how tightly each ligand binds.\n\n"
        "**How it is answered here.** In three steps, all from this project's "
        "own docked output: the pattern fixes **donor capacity** (A), donor "
        "capacity shows up in the **contacts actually formed** (B), and the "
        "**docking score** is then checked to see whether it can resolve any "
        "of this (C). Published affinities appear at the end as context but "
        "are deliberately not used — the reason is given there."
    )

    if need(affinity, f"h5_affinity{_sfx}.csv",
            f"scripts/05_affinity_h5.py --protocol {'focused' if _sfx else 'primary'}"):

        # ---------------------------------------------- A. pattern -> donors
        st.markdown("#### A · The pattern fixes donor capacity")
        st.caption("Read off the four ligand structures. Nothing here depends "
                   "on docking.")
        pa = (affinity[["ligand", "formula", "mw", "heavy_atoms",
                        "methyl_positions", "free_position", "n_donors"]]
              .drop_duplicates("ligand")
              .sort_values(["n_donors", "ligand"], ascending=[False, True]))
        pa_disp = pa.copy()
        pa_disp["ligand"] = pa_disp["ligand"].str.capitalize()
        pa_disp["methyl_positions"] = "N" + pa_disp[
            "methyl_positions"].str.replace("/", ", N", regex=False)
        pa_disp["free_position"] = pa_disp["free_position"].replace(
            {"none": "— none —"})
        pa_disp.columns = ["Ligand", "Formula", "MW", "Heavy atoms",
                           "Methylated at", "Free N–H at", "H-bond donors"]
        st.dataframe(pa_disp, hide_index=True, width="stretch")
        st.markdown(
            "Caffeine is methylated at all three positions, so it has **no "
            "ring N–H and cannot donate at all**. The other three each keep "
            "exactly one donor — but at a *different* position on the ring. "
            "That difference is what H5 is really claiming, and part B is "
            "where it gets tested."
        )

        # ------------------------------------------ B. donors -> H-bonds
        st.markdown("#### B · Donor capacity shows up in the contacts formed")
        if by_position is not None:
            bp = by_position.sort_values(
                ["hbonds_max", "hbonds_mean"], ascending=False).copy()
            n_runs = int(bp["runs"].sum())
            st.caption(
                f"Hydrogen bonds to Asn 6.55, as measured in the H4 tab, "
                f"across the {n_runs} runs that placed a pose in the "
                f"orthosteric site. Counted as true donor–acceptor pairs, not "
                f"as any two polar atoms sitting close.")

            lab = bp.copy()
            lab["label"] = lab.apply(
                lambda r: (f"{r['free_position']} free"
                           if r["free_position"] != "none" else "no free N–H")
                + f"<br>{r['ligand'].capitalize()}", axis=1)
            fig = px.bar(
                lab, x="label", y="hbonds_mean",
                color="ligand", color_discrete_map=LIGAND_COLOR,
                labels={"hbonds_mean": "Mean H-bonds to Asn 6.55",
                        "label": ""},
                title="Which free position anchors the pose best",
                text=lab["hbonds_mean"].map(lambda v: f"{v:.2f}"))
            fig.update_traces(textposition="outside", showlegend=False)
            fig.update_layout(height=390,
                              margin=dict(t=58, b=10, l=10, r=10))
            fig.update_yaxes(
                range=[0, max(1.9, lab["hbonds_mean"].max() * 1.35)])
            st.plotly_chart(fig, width="stretch")

            bd = bp[["ligand", "free_position", "n_donors", "runs",
                     "hbonds_max", "hbonds_mean", "runs_with_hbond",
                     "closest"]].copy()
            bd["ligand"] = bd["ligand"].str.capitalize()
            bd["free_position"] = bd["free_position"].replace(
                {"none": "— none —"})
            bd["closest"] = bd["closest"].map(lambda v: f"{v:.2f} Å")
            bd.columns = ["Ligand", "Free N–H at", "Donors", "Runs on site",
                          "Most H-bonds seen", "Mean H-bonds",
                          "Runs with ≥1", "Closest contact"]
            st.dataframe(bd, hide_index=True, width="stretch")

            # Caffeine and paraxanthine tie exactly, so the ranking is written
            # with a tie rather than an arbitrary order between them.
            tiers, seen = [], None
            for _, r in bp.iterrows():
                key = (r["hbonds_max"], r["hbonds_mean"])
                name = ("no free N–H" if r["free_position"] == "none"
                        else f"{r['free_position']} free")
                if key == seen:
                    tiers[-1].append(name)
                else:
                    tiers.append([name])
                    seen = key
            order = " → ".join(" ≈ ".join(t) for t in tiers)

            top = bp.iloc[0]
            n3 = bp[bp["free_position"] == "N3"]
            caf = bp[bp["free_position"] == "none"]
            # Whether a free N3-H beats caffeine's no donor at all depends on
            # the box, so the sentence is written from the numbers rather than
            # fixed to one protocol.
            if len(n3) and len(caf):
                d = float(n3.iloc[0]["hbonds_mean"]) - float(
                    caf.iloc[0]["hbonds_mean"])
                if abs(d) < 1e-9:
                    n3_txt = (
                        "A free N3–H (paraxanthine) does no better than "
                        "caffeine's no donor at all: at N3 the hydrogen "
                        "points away from the Asn 6.55 side chain rather "
                        "than toward it, so having the donor buys nothing.")
                elif d > 0:
                    n3_txt = (
                        f"A free N3–H (paraxanthine) comes last of the three "
                        f"donors, only {d:.2f} ahead of caffeine, which has "
                        f"no donor at all: at N3 the hydrogen points away "
                        f"from the Asn 6.55 side chain, so it buys very "
                        f"little.")
                else:
                    n3_txt = (
                        "A free N3–H (paraxanthine) does worse than "
                        "caffeine's no donor at all, so at N3 the hydrogen is "
                        "pointed away from Asn 6.55 and the donor buys "
                        "nothing.")
            else:
                n3_txt = ""
            st.success(
                f"**The H5 result.** Ranked by how well the pose gets "
                f"anchored: **{order}**. The three single-donor ligands do "
                f"*not* behave alike, so the effect is **position-specific** "
                f"and not just a matter of having a donor — which is exactly "
                f"what H5 claims. A free "
                f"{top['free_position']}–H ({top['ligand']}) anchors best, "
                f"averaging {float(top['hbonds_mean']):.2f} hydrogen bonds "
                f"across its {int(top['runs'])} on-site runs. {n3_txt}"
            )

            # The same ranking under a different search box is the strongest
            # thing that can be said for it here, so it is checked rather
            # than asserted.
            _other = load_csv(
                "h5_by_position.csv" if _sfx else "h5_by_position_focused.csv")
            if _other is not None and len(_other) == len(bp):
                _o = _other.sort_values(["hbonds_max", "hbonds_mean"],
                                        ascending=False)
                a = bp["free_position"].tolist()[:2]
                c = _o["free_position"].tolist()[:2]
                if a == c:
                    st.caption(
                        f"Checked against the other search box: the same two "
                        f"positions come top, in the same order "
                        f"({a[0]} then {a[1]}), so the ranking is not an "
                        f"artefact of the box size.")
                else:
                    st.caption(
                        f"Under the other search box the top two come out as "
                        f"{c[0]} then {c[1]} rather than {a[0]} then {a[1]}, "
                        f"so this part of the ranking is box-dependent and "
                        f"should be reported as such.")
        else:
            st.info("Run `scripts/05_affinity_h5.py` to generate the "
                    "by-position table.")

        # ------------------------------------------ C. pattern -> score
        st.markdown("#### C · Can the docking score see any of this?")
        st.caption("The honest answer is no, and saying so is part of the "
                   "result.")
        ins = affinity[affinity["in_orthosteric_site"] == True]  # noqa: E712
        piv = ins.pivot_table(index="ligand", columns=["receptor", "source"],
                              values="affinity", aggfunc="min")
        piv_disp = piv.copy()
        piv_disp.columns = [f"{r} · {s}" for r, s in piv.columns]
        piv_disp.index = [i.capitalize() for i in piv_disp.index]
        # A blank cell means that run placed no pose inside the orthosteric
        # site, so it has no on-site score to report - not that it failed.
        piv_disp = piv_disp.round(3).astype(object).where(
            piv_disp.notna(), "no on-site pose")
        st.dataframe(piv_disp, width="stretch")
        if piv.isna().any().any():
            st.caption(
                "“no on-site pose” marks the one run "
                "(A₁ / AlphaFold / theophylline) whose best pose landed "
                "outside the orthosteric site, so it has no on-site score to "
                "compare. It is excluded here rather than quietly counted.")

        spread = ins.groupby(["receptor", "source"])["affinity"].agg(
            lambda s: s.max() - s.min())
        best_counts = ins.loc[ins.groupby(["receptor", "source"])
                              ["affinity"].idxmin(), "ligand"].value_counts()
        c1, c2, c3 = st.columns(3)
        c1.metric("Widest gap between the four", f"{spread.max():.2f} kcal/mol",
                  "within one receptor and source", delta_color="off")
        c2.metric("Vina's own stated error", "≈ 2.0 kcal/mol",
                  "five times larger", delta_color="off")
        c3.metric("Best-scoring ligand", best_counts.index[0].capitalize(),
                  f"in {int(best_counts.iloc[0])} of "
                  f"{int(best_counts.sum())} cells", delta_color="off")
        st.warning(
            "**Every gap between the four ligands is smaller than the scoring "
            "function's error**, so the score cannot rank them — any ordering "
            "read off it would be noise. Worse, the weak ordering it does "
            "show runs the wrong way for H5: caffeine scores *best* in every "
            "cell despite having no donor at all. Caffeine is also the "
            "largest of the four (14 heavy atoms against 13), and Vina's "
            "hydrophobic and desolvation terms both scale with buried "
            "surface. The score is tracking **size**, not methylation "
            "position, so it is the wrong instrument for H5. The contact "
            "geometry in part B is the right one."
        )

        # ------------------------------------------ literature context
        with st.expander("Published affinities — why they are not used here"):
            st.markdown(
                "H5 is argued from contact geometry, not from a correlation "
                "against literature values. That is a deliberate choice, not "
                "a gap.\n\n"
                "**No single published study reports Kᵢ for all four "
                "xanthines at both human A₁ and A₂ᴀ under one assay.** The "
                "numbers in circulation are a mix of Kᵢ, IC₅₀ and "
                "“effective concentration”, from different labs, different "
                "radioligands, and often an unstated species. Some are "
                "reported against the A₂ subtype as a whole (A₂ᴀ plus A₂ʙ) "
                "rather than A₂ᴀ alone. Correlating a docking score against "
                "a column assembled from four such sources would produce a "
                "number that *looks* like validation and is not one — four "
                "points, mismatched assays, and a ρ anyone could move by "
                "swapping one citation.\n\n"
                "What is on file, as orientation only:")
            if ki_lit is not None:
                kd = ki_lit.dropna(subset=["ki_uM"]).copy()
                if len(kd):
                    kd["ligand"] = kd["ligand"].str.capitalize()
                    show = [c for c in ["ligand", "receptor", "ki_uM",
                                        "value_type", "species", "source",
                                        "note"] if c in kd.columns]
                    names = {"ligand": "Ligand", "receptor": "Target",
                             "ki_uM": "Value (µM)", "value_type": "Type",
                             "species": "Species", "source": "Source",
                             "note": "Caveat"}
                    kd = kd[show]
                    kd.columns = [names[c] for c in show]
                    st.dataframe(kd, hide_index=True, width="stretch")
            st.markdown(
                "Not one of these rows is a verified human Kᵢ from a matched "
                "set, so none is quoted as validation. If such a set is ever "
                "obtained from one internally consistent source, marking "
                "every row `verified=TRUE` in `data/ki_literature.csv` "
                "switches an optional rank-agreement check on automatically "
                "in `scripts/05_affinity_h5.py` — no code change needed.")

        # ------------------------------------------ verdict
        st.markdown("#### H5 — verdict")
        # Read the two ceilings from the data rather than hard-coding them,
        # so the verdict stays true if the protocol is switched.
        _ins = affinity[affinity["in_orthosteric_site"] == True]  # noqa: E712
        _zero = int(_ins[_ins["n_donors"] == 0]["hbond_count"].max())
        _one = int(_ins[_ins["n_donors"] == 1]["hbond_count"].max())
        v1, v2 = st.columns(2)
        with v1:
            st.markdown(
                "**Supported — by contact geometry**\n\n"
                "- Which nitrogen stays free fixes donor capacity: caffeine "
                "0, the other three 1 each.\n"
                f"- Caffeine reaches at most **{_zero}** H-bond"
                f"{'' if _zero == 1 else 's'} to Asn 6.55; the donor-bearing "
                f"ligands reach **{_one}**.\n"
                "- The three single-donor ligands differ from each other, so "
                "the effect is position-specific.\n"
                "- Both crystal structures show the same thing "
                "independently.")
        with v2:
            st.markdown(
                "**Not supported — by docking score**\n\n"
                f"- All four fall within **{spread.max():.2f} kcal/mol**, "
                f"well inside Vina's ≈2 kcal/mol error.\n"
                "- The ordering follows heavy-atom count, so it is "
                "confounded by ligand size.\n"
                "- H5 is therefore not argued from the score.\n"
                "- Experimental affinities withheld: no like-for-like set "
                "exists.")

    # --- the structural ceiling, measured ---
    if contacts is not None and "ligand_has_donor" in contacts:
        ins = contacts[contacts["in_orthosteric_site"] == True]  # noqa: E712
        nod = ins[~ins["ligand_has_donor"].astype(bool)]
        don = ins[ins["ligand_has_donor"].astype(bool)]
        if len(nod) and len(don):
            st.markdown("##### Why caffeine cannot do what the others can")
            k1, k2, k3 = st.columns(3)
            k1.metric("Caffeine — most H-bonds seen",
                      f"{int(nod.hbond_count.max())}",
                      "no free N–H to donate", delta_color="off")
            k2.metric("Free N–H ligands — most seen",
                      f"{int(don.hbond_count.max())}",
                      "N1-H, N3-H or N7-H", delta_color="off")
            k3.metric("Crystal structures agree", "1 vs 2",
                      "A2A·caffeine vs A1·PSB36", delta_color="off")
            st.markdown(
                "Hydrogen bonds are counted as donor–acceptor pairs, not as "
                "any two polar atoms that happen to sit close. The Asn 6.55 "
                "side chain offers one donor (ND2) and one acceptor (OD1). "
                "Caffeine is methylated at N1, N3 and N7, so it has no N–H "
                "and can only accept — **one** bond at most. The other three "
                "keep one free N–H, so they can donate and accept at once, "
                "giving **two**. The two crystal structures show exactly "
                "this: caffeine in 5MZP makes one contact at 2.89 Å, while "
                "the A1 ligand in 5N2S, which has a free N–H, makes two at "
                "2.75 and 2.85 Å.\n\n"
                "That is H5's mechanism showing up inside H4's measurements: "
                "the methyl pattern sets a hard ceiling on how well the "
                "conserved core can be anchored."
            )
            st.markdown("##### See it: a ligand with a free N–H beside caffeine")
            cc1, cc2 = st.columns(2)
            with cc1:
                inline_pose_3d(None, f"A2A_xray_theophylline{_sfx}", "h5a",
                               "Theophylline — free N7–H, so it can donate "
                               "and accept.")
            with cc2:
                inline_pose_3d(None, f"A2A_xray_caffeine{_sfx}", "h5b",
                               "Caffeine — every nitrogen methylated, so it "
                               "can only accept.")


# ---------------------------------------------------------------- 3D
with tabs[4]:
    st.subheader("Docked poses in the binding site")
    pose_files = sorted(glob.glob(os.path.join(POSES, "*.pdbqt")))
    pose_files = [p for p in pose_files if not os.path.basename(p).startswith("control_")]
    # Keep only the poses belonging to the protocol chosen in the sidebar,
    # otherwise the list silently mixes the two box sizes and the viewer can
    # show a pose whose numbers disagree with the H4 table.
    if _sfx:
        pose_files = [p for p in pose_files
                      if os.path.basename(p).endswith(f"{_sfx}.pdbqt")]
    else:
        pose_files = [p for p in pose_files
                      if not os.path.basename(p).endswith("_focused.pdbqt")]
    if not pose_files:
        st.warning("No pose files yet. Run `scripts/03_dock.py`.")
    else:
        labels = [os.path.basename(p).replace(".pdbqt", "") for p in pose_files]

        KEY_RESIDUES = {
            "A1": [(254, "Asn254 (6.55)"), (171, "Phe171 (45.52)"),
                   (250, "Leu250")],
            "A2A": [(253, "Asn253 (6.55)"), (168, "Phe168 (45.52)"),
                    (249, "Leu249")],
        }

        def _parts(name):
            bits = name.replace("_focused", "").split("_")
            return bits[0], bits[1], "_".join(bits[2:])

        def pose_bundle(name):
            """Ligand atoms, key residues and measured H-bonds for one pose."""
            fp = os.path.join(POSES, name + ".pdbqt")
            if not os.path.exists(fp):
                return None, [], {}, []
            stem_ = None
            for s_, spec in (rmap or {}).items():
                if name.startswith(f"{spec['receptor']}_{spec['source']}_"):
                    stem_ = s_
                    break
            atoms = read_pose_atoms(fp, model=1)
            res, hb = {}, []
            if stem_:
                rec_pdb = os.path.join(REC, f"{stem_}_clean.pdb")
                if os.path.exists(rec_pdb):
                    keys = KEY_RESIDUES[rmap[stem_]["receptor"]]
                    rec_atoms = read_receptor_atoms(rec_pdb)
                    for num, label in keys:
                        res[label] = [a for a in rec_atoms
                                      if a["resseq"] == num
                                      and a["name"] not in ("N", "C", "O")]
                    for pa in [a for a in res.get(keys[0][1], [])
                               if a["name"] in ("ND2", "OD1")]:
                        for la in atoms:
                            if la["element"] in ("N", "O"):
                                d = float(np.linalg.norm(pa["xyz"] - la["xyz"]))
                                if d <= 3.5:
                                    hb.append((pa["xyz"], la["xyz"],
                                               f"{pa['name']}–{la['name']} "
                                               f"{d:.2f} Å"))
            return stem_, atoms, res, hb

        # Three plain controls instead of one long pose name: the receptor was
        # selectable before, but only by reading it out of a string like
        # "A1_alphafold_caffeine_focused", so it was easy to miss that A2A was
        # there at all.
        recs = sorted({_parts(l)[0] for l in labels})
        srcs = sorted({_parts(l)[1] for l in labels})
        ligs = sorted({_parts(l)[2] for l in labels})
        _SRC_LABEL = {"xray": "X-ray crystal", "alphafold": "AlphaFold"}

        cR, cS, cL = st.columns([1.1, 1.2, 1])
        rec_pick = cR.radio("Receptor", recs, horizontal=True, key="p3rec",
                            format_func=lambda r: f"{r} receptor")
        src_pick = cS.radio("Structure source", srcs, horizontal=True,
                            key="p3src",
                            format_func=lambda x: _SRC_LABEL.get(x, x))
        lig_pick = cL.selectbox("Ligand", ligs, key="p3lig",
                                format_func=lambda x: x.capitalize())

        def _name(r, s, l):
            n = f"{r}_{s}_{l}{_sfx}"
            return n if n in labels else None

        pick = _name(rec_pick, src_pick, lig_pick)
        if pick is None:
            st.warning("No pose file for that combination; showing the first "
                       "available instead.")
            pick = labels[0]
        path = os.path.join(POSES, pick + ".pdbqt")
        stem, lig, residues, hbonds = pose_bundle(pick)

        FIGS = os.path.join(ROOT, "figures")
        _ov = os.path.join(FIGS, f"{pick}_overview.png")
        _pk = os.path.join(FIGS, f"{pick}_pocket.png")
        _has_render = os.path.exists(_ov) and os.path.exists(_pk)

        options = (["Rendered figure"] if _has_render else []) + [
            "Binding site close-up", "Receptor in the neuronal membrane"]
        if len(recs) > 1:
            options.append("Compare A1 vs A2A")
        view = st.radio("View", options, horizontal=True, key="view3d")

        if view == "Rendered figure":
            c1, c2 = st.columns(2)
            with c1:
                st.image(_ov, caption="Whole receptor, ligand in the pocket")
            with c2:
                st.image(_pk, caption="Binding site, key residues labelled, "
                                      "measured hydrogen bonds dashed")
            st.caption(
                "Ray-traced in PyMOL from the same docked coordinates the "
                "measurements use — only pose 1 of the run is drawn, the one "
                "the H4 numbers describe. Regenerate or restyle these with "
                "`python scripts/06_render_pymol.py --all`; add `--bg black` "
                "for slides, `--movie` for a rotating clip."
            )
        elif view == "Compare A1 vs A2A":
            st.markdown(
                f"**{lig_pick.capitalize()}** in both receptors, same "
                f"structure source ({_SRC_LABEL.get(src_pick, src_pick)}), "
                f"same protocol. Rotate either panel; the two are independent."
            )
            pair = [(r, _name(r, src_pick, lig_pick)) for r in ("A1", "A2A")]
            cols = st.columns(2)
            for col, (r, nm) in zip(cols, pair):
                with col:
                    st.markdown(f"##### {r} receptor")
                    if nm is None:
                        st.info(f"No {r} pose for this combination.")
                        continue
                    _, l2, res2, hb2 = pose_bundle(nm)
                    st.plotly_chart(
                        pose_figure(l2, res2, hb2, title="", receptor=r),
                        width="stretch", key=f"cmp3d_{r}")
                    # The dashes are drawn on proximity alone; the table below
                    # counts only chemically valid donor-acceptor pairs, so
                    # the two numbers can differ. Say so rather than leaving
                    # it to be spotted.
                    st.caption(
                        f"{len(hb2)} dashed line(s): any ligand N or O within "
                        f"3.5 Å of Asn 6.55. The table counts only those that "
                        f"are valid donor–acceptor pairs — that is the number "
                        f"H4 uses.")

            if contacts is not None:
                rows = {}
                for r, nm in pair:
                    if nm is None:
                        continue
                    sel = contacts[(contacts["receptor"] == r)
                                   & (contacts["source"] == src_pick)
                                   & (contacts["ligand"] == lig_pick)]
                    if not sel.empty:
                        rows[r] = sel.iloc[0]
                if len(rows) == 2:
                    spec = [
                        ("Docking score (kcal/mol)", "affinity", "{:.2f}"),
                        ("H-bonds to Asn 6.55", "hbond_count", "{:.0f}"),
                        ("Closest H-bond (Å)", "hbond_min_dist", "{}"),
                        ("Ring centroid distance (Å)", "pistack_dist", "{}"),
                        ("Ring plane angle (°)", "pistack_angle", "{}"),
                        ("Leucine contact (Å)", "leu_min_dist", "{}"),
                    ]
                    tbl = []
                    for label, col, fmt in spec:
                        rec = {"Measurement": label}
                        for r in ("A1", "A2A"):
                            v = rows[r].get(col)
                            try:
                                rec[r] = fmt.format(v)
                            except (ValueError, TypeError):
                                rec[r] = "—" if v is None else str(v)
                        tbl.append(rec)
                    st.markdown("##### The same measurements, side by side")
                    st.dataframe(pd.DataFrame(tbl), hide_index=True,
                                 width="stretch")
                    st.caption(
                        "This is the comparison H4 rests on: the same ligand, "
                        "the same three contacts, measured in both receptors. "
                        "Where the two columns agree, the pose is conserved "
                        "across subtypes; where they differ, it is almost "
                        "always the hydrogen bond — the contact H5 explains."
                    )
                elif rows:
                    st.info("Contact numbers are available for only one of "
                            "the two receptors in this combination.")

        elif view == "Binding site close-up":
            _rec = rmap[stem]["receptor"] if stem else None
            fig = pose_figure(lig, residues, hbonds,
                              title=pick.replace("_", "  ·  "),
                              receptor=_rec)
            st.plotly_chart(fig, width="stretch")
        else:
            if not stem:
                st.warning("Receptor for this pose could not be resolved.")
            else:
                ca_atoms = [a for a in read_receptor_atoms(
                    os.path.join(REC, f"{stem}_clean.pdb")) if a["name"] == "CA"]
                frame = membrane_frame(ca_atoms)
                depth = float((np.array(
                    [a["xyz"] for a in lig]).mean(axis=0) - frame["centre"])
                    @ frame["axis"]) - frame["outer"]
                fig = membrane_figure(ca_atoms, lig, residues, frame,
                                      title=pick.replace("_", "  ·  "),
                                      receptor=rmap[stem]["receptor"])
                st.plotly_chart(fig, width="stretch")
                c1, c2, c3 = st.columns(3)
                c1.metric("Ligand depth below outer face", f"{abs(depth):.1f} Å")
                c2.metric("Bilayer core modelled", f"{MEMBRANE_T:.0f} Å")
                c3.metric("Hydrophobic residues in that band",
                          f"{frame['hydrophobic_fraction']:.0%}")
                st.markdown(
                    """
**What this shows, and how it was derived.** The receptor is a membrane
protein: in a neuron it sits in the plasma membrane with its ligand pocket
opening to the outside. The two translucent planes are an *estimate* of the
lipid bilayer, taken from the structure itself — the long axis of the 7TM
bundle is used as the membrane normal, oriented by the N-terminus, and the
bilayer is placed as the 30 Å band along that axis with the highest fraction
of hydrophobic residues. It is geometry and composition, **not** an
experimental membrane position, and it is not a docking result.

The point it makes is consistent across all four structures in this project:
the xanthine binds in a pocket only a few Ångström below the outer membrane
face. Adenosine produced in the extracellular space reaches that pocket from
above, and the G protein couples on the opposite face about 30 Å away — so
a molecule binding here, at the top of the bundle, controls signalling that
is transmitted from the other end of the protein.
                    """
                )
        if view == "Binding site close-up":
            st.caption(
            "The docked ligand is in yellow-brown; coloured sticks are the three key "
            "residues; dashed blue lines are heavy-atom contacts to Asn 6.55 "
            "within 3.5 Å. Drag to rotate, scroll to zoom. Rendered with "
            "Plotly rather than py3Dmol so it needs no external script and "
            "works offline."
            )

        if contacts is not None:
            parts = pick.replace("_focused", "").split("_")
            if len(parts) >= 3:
                row = contacts[(contacts["receptor"] == parts[0])
                               & (contacts["source"] == parts[1])
                               & (contacts["ligand"] == "_".join(parts[2:]))]
                if not row.empty:
                    r = row.iloc[0]
                    c1, c2, c3, c4 = st.columns(4)
                    c1.metric("Score", f"{r['affinity']:.2f}")
                    c2.metric("Closest H-bond", f"{r['hbond_min_dist']} Å")
                    c3.metric("Stack distance", f"{r['pistack_dist']} Å")
                    c4.metric("Stack angle", f"{r['pistack_angle']}°")
                    if not bool(r.get("in_orthosteric_site", True)):
                        st.warning(
                            "No pose for this run landed in the orthosteric "
                            f"site — the closest came within "
                            f"{r['centroid_to_site']} Å of the site centre. "
                            "What is drawn is the best-scoring pose overall, "
                            "which is somewhere else on the receptor."
                        )


# ---------------------------------------------------------------- neuro
with tabs[5]:
    st.subheader("What A1 vs A2A selectivity means in the brain")
    st.info(
        "**Nothing on this tab is a result of the docking.** Docking cannot "
        "tell you where a receptor is expressed. What the docking contributes "
        "is the first link in the chain — how strongly each xanthine binds "
        "each subtype. Where those subtypes sit, and what blocking them does, "
        "comes from PET, autoradiography and immunohistochemistry in the "
        "literature. Keeping the two apart is the difference between a "
        "discussion section and an overclaim.",
        icon="⚠️",
    )
    # Streamlit strips raw <svg> from markdown, so the diagram goes through a
    # component iframe. The iframe inherits no theme, hence the explicit flag.
    # Light, to match the pinned theme (see the note on the process diagram).
    # The SVG keeps its 980x470 ratio and is capped at 980px wide, so the
    # frame needs the full scaled height or the bottom row is cut off.
    st.components.v1.html(diagram_html(dark=False), height=510,
                          scrolling=True)

    st.markdown("##### The two subtypes side by side")
    bio = pd.DataFrame([
        {"": "G protein", "A1": RECEPTOR_BIOLOGY[0]["gprotein"],
         "A2A": RECEPTOR_BIOLOGY[1]["gprotein"]},
        {"": "Where in the brain", "A1": RECEPTOR_BIOLOGY[0]["regions"],
         "A2A": RECEPTOR_BIOLOGY[1]["regions"]},
        {"": "Which neurons", "A1": RECEPTOR_BIOLOGY[0]["neurons"],
         "A2A": RECEPTOR_BIOLOGY[1]["neurons"]},
        {"": "Effect of blockade", "A1": RECEPTOR_BIOLOGY[0]["blockade"],
         "A2A": RECEPTOR_BIOLOGY[1]["blockade"]},
    ])
    # st.dataframe clips long cells to one line, which cut every entry here
    # off mid-sentence. st.table wraps instead, so the prose is readable.
    st.table(bio.set_index(""))

    st.markdown("##### Why this matters for H4 and H5")
    st.markdown(
        """
Caffeine is a **non-selective** antagonist — it blocks both subtypes at the
concentrations a cup of coffee produces. That is exactly why selectivity is
the interesting question: a xanthine that favoured one subtype would act on a
different population of neurons, in a different part of the brain, with a
different behavioural consequence.

The H4 result sharpens this. The contact that turned out **not** to be
conserved across the four ligands is the hydrogen bond to Asn 6.55 — the one
polar anchor in an otherwise hydrophobic sandwich. If the aromatic packing is
common to every xanthine and the hydrogen bond is what varies, then the
hydrogen bond is the natural place for subtype preference to be decided, and
it is also what the methylation pattern modulates (H5) — and, as H5 shows,
which nitrogen is left free decides how much it is modulated. The selectivity
filter your
H3 teammate is testing, Thr270 in A1 against Met270 in A2A, sits in the same
pocket.

So the three hypotheses are one argument: **what the methyl groups do to the
polar contact (H5) determines how well the conserved core is anchored (H4),
which decides A1-versus-A2A preference (H3) — and because those two subtypes
live on different neurons in different regions, that preference is what sets
the functional effect.**
        """
    )
    st.caption(
        "Write the brain-level claims with these citations attached, and read "
        "each paper before citing it — the summaries here were drawn from the "
        "linked sources but you are the one signing the report."
    )
    st.markdown("---")
    st.markdown("##### What actually happens when caffeine is there")
    st.markdown(
        """
**No chemical reaction takes place.** Caffeine is not consumed, nothing is
broken, no covalent bond forms. It is a *reversible competitive antagonist*:
it occupies the same orthosteric pocket adenosine uses, binds without
switching the receptor on, and adenosine cannot bind while it sits there.
When caffeine dissociates, normal adenosine signalling resumes.

That is precisely what H4 provides the evidence for. Showing that all four
xanthines occupy the adenosine pocket, contacting the same Phe 45.52 and
Asn 6.55, is what makes "competitive at the orthosteric site" a measured
statement rather than an assumption.
        """
    )
    # Both receptors can be shown here, not just whichever came first in the
    # map: the two subtypes sit on different neurons, so the blockade means
    # different things and the viewer should be able to switch.
    # Keyed by receptor AND source, so an X-ray structure and an AlphaFold
    # model of the same receptor are both reachable and each panel can say
    # which one it is drawing.
    mech_opts = {}
    for _s, _spec in (rmap or {}).items():
        mech_opts[(_spec["receptor"], _spec["source"])] = _s

    SCEN_LABEL = {"adenosine": "Without caffeine", "caffeine": "With caffeine"}
    SRC_LABEL = {"xray": "X-ray crystal", "alphafold": "AlphaFold (predicted)"}

    @st.cache_data(show_spinner=False)
    def mech_inputs(stem_key, sfx):
        """CA trace, membrane frame and docked caffeine pose for one structure."""
        rec_pdb = os.path.join(REC, f"{stem_key}_clean.pdb")
        spec = rmap[stem_key]
        caff_path = None
        for cand in (f"{spec['receptor']}_{spec['source']}_caffeine{sfx}.pdbqt",
                     f"{spec['receptor']}_{spec['source']}_caffeine.pdbqt"):
            if os.path.exists(os.path.join(POSES, cand)):
                caff_path = os.path.join(POSES, cand)
                break
        if not (os.path.exists(rec_pdb) and caff_path):
            return None
        ca = [a for a in read_receptor_atoms(rec_pdb) if a["name"] == "CA"]
        return ca, membrane_frame(ca), read_pose_atoms(caff_path, model=1)

    def panel_spec(stem_key, scen_key, heading):
        got = mech_inputs(stem_key, _sfx)
        if got is None:
            return None
        ca, frame, caff = got
        return dict(ca_atoms=ca, membrane=frame, caffeine_atoms=caff,
                    scenario=scen_key,
                    receptor_label=rmap[stem_key]["receptor"],
                    heading=heading)

    mech_struct = None
    if mech_opts:
        _recs = sorted({r for r, _ in mech_opts})
        _srcs = sorted({sc for _, sc in mech_opts})

        _modes = ["Single view"]
        if len(_recs) > 1:
            _modes.append("Compare A1 vs A2A")
        _modes.append("Compare with vs without caffeine")

        cM, cSrc = st.columns([2.1, 1])
        mode = cM.radio("Show", _modes, horizontal=True, key="mechmode")
        # Which structure the backbone comes from is a real caveat, not a
        # detail: an AlphaFold model is a prediction. It is chosen here and
        # named on every panel.
        src = (cSrc.radio("Structure source", _srcs, horizontal=True,
                          key="mechsrc",
                          format_func=lambda x: SRC_LABEL.get(x, x))
               if len(_srcs) > 1 else _srcs[0])

        def stem_for(rname):
            return mech_opts.get((rname, src)) or next(
                (v for (r, _), v in mech_opts.items() if r == rname), None)

        if mode == "Compare A1 vs A2A":
            scen = st.radio("Scenario", list(SCEN_LABEL), horizontal=True,
                            key="mechscen_r",
                            format_func=lambda k: SCEN_LABEL[k], index=1)
            st.markdown(
                f"**{SCEN_LABEL[scen]}**, both receptors, "
                f"{SRC_LABEL.get(src, src)} structures, same protocol. "
                f"One Play button drives both panels."
            )
            specs = [panel_spec(stem_for(r), scen, f"{r} receptor")
                     for r in _recs[:2]]
            if all(specs):
                st.plotly_chart(mechanism_pair_figure(specs),
                                width="stretch", key=f"mechpair_r_{src}_{scen}")
            else:
                st.info("Pose or structure file missing for one of the "
                        "receptors at this source.")
            if scen == "caffeine":
                st.caption(
                    "Same molecular event in both subtypes — caffeine "
                    "occupies the orthosteric pocket and the G protein stays "
                    "off. What differs is downstream: A1 sits mostly on "
                    "presynaptic terminals, A2A on striatal D2-expressing "
                    "neurons, so the same blockade has two different "
                    "behavioural consequences."
                )
            else:
                st.caption(
                    "With the pocket free, adenosine reaches it in both "
                    "subtypes and both G proteins switch on. The signalling "
                    "that follows differs — A1 couples to an inhibitory G "
                    "protein, A2A to a stimulatory one — which is why the "
                    "same blockade later has two different consequences."
                )

        elif mode == "Compare with vs without caffeine":
            rname = (st.radio("Receptor", _recs, horizontal=True,
                              key="mechrec_c",
                              format_func=lambda r: f"{r} receptor")
                     if len(_recs) > 1 else _recs[0])
            st.markdown(
                f"**{rname} receptor**, {SRC_LABEL.get(src, src)} structure, "
                f"with and without caffeine in the pocket. One Play button "
                f"drives both panels — watch the G protein at the bottom."
            )
            specs = [panel_spec(stem_for(rname), k, SCEN_LABEL[k])
                     for k in ("adenosine", "caffeine")]
            if all(specs):
                st.plotly_chart(mechanism_pair_figure(specs),
                                width="stretch",
                                key=f"mechpair_s_{rname}_{src}")
            else:
                st.info("Pose or structure file missing for this receptor "
                        "at this source.")
            st.caption(
                "Left: adenosine reaches the pocket and the G protein turns "
                "green — the sleep signal is sent. Right: caffeine is already "
                "there, adenosine stalls and drifts away, and the G protein "
                "stays grey. Nothing is consumed and no bond forms; the seat "
                "is simply taken."
            )

        else:
            rname = (st.radio("Receptor", _recs, horizontal=True,
                              key="mechrec",
                              format_func=lambda r: f"{r} receptor")
                     if len(_recs) > 1 else _recs[0])
            mech_struct = stem_for(rname)

    if mech_struct:
        got = mech_inputs(mech_struct, _sfx)
        if got:
            ca_atoms, frame, caff = got
            scen = st.radio("Scenario", list(SCEN_LABEL), horizontal=True,
                            key="mech", format_func=lambda k: SCEN_LABEL[k])
            st.markdown(
                f"**{rmap[mech_struct]['receptor']} receptor**, "
                f"{SRC_LABEL.get(rmap[mech_struct]['source'], '')} structure."
            )
            st.plotly_chart(
                mechanism_figure(ca_atoms, frame, caff, scenario=scen,
                                 receptor_label=rmap[mech_struct]["receptor"]),
                width="stretch", key="mech_single")
            st.caption(
                "Press Play. **Real in this scene:** the receptor backbone, "
                "the caffeine pose in the pocket, and the bilayer estimated "
                "from the structure's own geometry — all from this project's "
                "files. **Schematic:** the adenosine molecules, the G protein "
                "and the activation state. The molecular traffic is drawn to "
                "explain the mechanism, not measured."
            )
            st.markdown(
                f"""
Switch between the two scenarios and watch the intracellular face. With
adenosine alone, a molecule reaches the pocket and the G protein is marked
activated. With caffeine in the pocket — the actual docked coordinates from
your run — adenosine approaches, cannot bind and drifts away, and the G
protein stays off.

What that blockade *means* depends on which receptor you are looking at, and
this is the step most write-ups get wrong by generalising. At **A1**, mostly
presynaptic and inhibitory, removing adenosine's signal lifts a brake on
excitatory transmission. At **A2A**, on striatal D2-expressing neurons,
removing it relieves A2A's opposition to D2 signalling. Same molecular event,
two different consequences, because the two subtypes sit on different neurons.
                """
            )
        else:
            st.info("Run the docking pipeline to enable the mechanism model.")

    st.markdown("##### Sources for this tab")
    for label, url in SOURCES:
        st.markdown(f"- [{label}]({url})")


# ---------------------------------------------------------------- methods
with tabs[6]:
    st.subheader("Methods and provenance")
    st.markdown(
        """
**Ligands.** Built from canonical SMILES with RDKit (ETKDGv3, fixed random
seed, MMFF94 optimisation), converted to PDBQT with OpenBabel and Gasteiger
charges. All four treated as neutral at pH 7.4. One protocol for all four.

**Receptors.** Waters, ions, lipids and co-crystallised ligands stripped;
a single chain kept. Converted to rigid PDBQT with OpenBabel.

**Box.** Two protocols, both centred on the co-crystallised ligand's
centroid and both run in full: a 16 Å primary box and a 12 Å focused box.
The focused box is the one reported, because it redocked the control better
(A1 0.88 Å against 2.00 Å) — a decision made on the control, not on H4. For
the AlphaFold models the centre is transferred from the matching experimental
structure by Kabsch superposition on shared CA atoms.

**Docking.** AutoDock Vina 1.2.3, exhaustiveness 32, 9 modes, fixed seed,
identical settings for every run.

**Control.** The co-crystallised ligand is redocked into its own structure
and the RMSD to the crystal pose reported. This is the check that makes the
rest interpretable.

**Limits worth stating in the write-up.** Docking scores rank close
affinities poorly; these ligands differ by a single methyl group; four data
points per receptor cannot support a significance claim; receptors are
treated as rigid.
        """
    )
    st.markdown("##### Structures and accessions")
    st.table(pd.DataFrame([
        {"Receptor": "Human A\u2081", "UniProt": "P30542",
         "Predicted": "AlphaFold P30542", "Experimental": "PDB 5N2S",
         "Resolution": "3.3 Å", "Co-crystal ligand": "PSB36-like (8K8)"},
        {"Receptor": "Human A\u2082\u1d00", "UniProt": "P29274",
         "Predicted": "AlphaFold P29274", "Experimental": "PDB 5MZP",
         "Resolution": "2.1 Å", "Co-crystal ligand": "Caffeine (CFF)"},
    ]).set_index("Receptor"))
    st.caption(
        "The same four structures the rest of the group uses. Note the "
        "asymmetry: the A\u2082\u1d00 crystal contains caffeine itself, so its "
        "control redocks the very ligand under study, while the A\u2081 crystal "
        "contains PSB36 — every A\u2081 caffeine pose here is docked, never "
        "crystallographic."
    )

    if manifest:
        st.markdown("##### Per-file detail, as prepared")
        rows = []
        for e in manifest:
            spec = (rmap or {}).get(e["stem"], {})
            rows.append(dict(
                File=e["file"],
                Receptor=e.get("receptor"),
                Source=spec.get("source"),
                Resolution=e.get("resolution"),
                Ligand=(e["cocrystal_ligand"] or {}).get("resname") if e.get("cocrystal_ligand") else None,
                Chain=e.get("chain_used"),
                Atoms=e.get("n_protein_atoms"),
                Assignment=e.get("assignment_reason"),
                Box=spec.get("box_center_origin"),
            ))
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        st.caption(
            "Receptor identity is read from each structure's own sequence "
            "(the residue at 7.35 differs between A1 and A2A), not from the "
            "filename."
        )
    st.markdown("##### Two preparation traps, and how they were handled")
    st.markdown(
        """
**5N2S author numbering is offset by −1105.** Taken at face value, the
residue called Asn254 (position 6.55) is a *leucine*, and every hydrogen-bond
distance to it would be confidently wrong. Each crystal chain is therefore
aligned against both AlphaFold models at every integer offset, and only
blocks above 70% identity are kept. That also removes the BRIL fusion
automatically, since it aligns at 15–19% against the receptor.

**Caffeine in 5MZP is modelled in two alternate orientations.** Read without
filtering it appears as 28 atoms — twice a caffeine. One altloc is selected
and the alternate is reported separately rather than merged.

Both are the same class of problem H1 solves with PDBe SIFTS mapping and H3
describes for the alternate caffeine poses; the routes differ, the
requirement does not.
        """
    )

    st.markdown("##### Key references")
    st.markdown(
        "- Cheng et al. 2017 - X-ray structures of human A1 and A2A with xanthines\n"
        "- Doré et al. 2011 - A2A with caffeine (PDB 3RFM)\n"
        "- Arnaud 2011 - pharmacokinetics and metabolism of the "
        "methylxanthines\n"
        "- Franco et al. 2013 - methylxanthine actions at adenosine "
        "receptors\n"
        "- Daly et al. 1985 - xanthine structure-activity at adenosine "
        "receptors\n\n"
        "The last three are cited for context only. None of them reports a "
        "matched set of human A₁ and A₂ᴀ Kᵢ values for "
        "all four xanthines, which is why H5 is argued from contact geometry "
        "instead - see the H5 tab. Check every residue number against the "
        "paper before it goes into the report."
    )
