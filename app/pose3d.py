"""
Self-contained 3D pose viewer built on Plotly.

py3Dmol pulls its JavaScript from a CDN at render time, so it fails wherever
that CDN is unreachable - an offline demo, a locked-down network, a conference
wifi. The viewer here uses Plotly, which Streamlit already bundles, so it
renders from the page itself with nothing to fetch. It is rotatable and
zoomable like any Plotly 3D figure.
"""
import numpy as np
import plotly.graph_objects as go

# Receptor identity colours, matching the convention used across the project:
# A1 blue, A2A green. Every view that draws a receptor takes its colour from
# here, so a reader learns the pairing once and it holds everywhere.
RECEPTOR_COLORS = {
    "A1":  dict(main="#4A9BE8", deep="#1E5FA8", glow="#8FC4F5", name="A1"),
    "A2A": dict(main="#2FBE92", deep="#13805F", glow="#7FE3C4", name="A2A"),
}
DEFAULT_RECEPTOR = dict(main="#8A96A8", deep="#5A6676", glow="#B8C2D0", name="receptor")


def receptor_palette(receptor):
    return RECEPTOR_COLORS.get(str(receptor), DEFAULT_RECEPTOR)


# Ligand carbons are drawn in a warm yellow so they read against either
# receptor colour; heteroatoms keep their conventional colours.
LIGAND_CARBON = "#F5C542"

ELEMENT_COLOR = {
    "C": LIGAND_CARBON, "N": "#4D8DF0", "O": "#E8503A",
    "S": "#D9B13B", "H": "#CCCCCC",
}
ELEMENT_SIZE = {"C": 7, "N": 7.5, "O": 7.5, "S": 9, "H": 4}

# Covalent-radius sum thresholds, generous enough for modelled geometry.
BOND_MAX = {("C", "C"): 1.75, ("C", "N"): 1.70, ("C", "O"): 1.65,
            ("N", "N"): 1.65, ("N", "O"): 1.60, ("O", "O"): 1.60,
            ("C", "S"): 1.95, ("S", "O"): 1.95, ("N", "S"): 1.95,
            ("S", "S"): 2.10}


def _bond_cutoff(a, b):
    return BOND_MAX.get((a, b)) or BOND_MAX.get((b, a)) or 1.75


def _bond_traces(atoms, color, width, name, legend=True):
    xs, ys, zs = [], [], []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            d = np.linalg.norm(atoms[i]["xyz"] - atoms[j]["xyz"])
            if d <= _bond_cutoff(atoms[i]["element"], atoms[j]["element"]):
                p, q = atoms[i]["xyz"], atoms[j]["xyz"]
                xs += [p[0], q[0], None]
                ys += [p[1], q[1], None]
                zs += [p[2], q[2], None]
    return go.Scatter3d(
        x=xs, y=ys, z=zs, mode="lines", name=name,
        line=dict(color=color, width=width), hoverinfo="skip",
        showlegend=legend,
    )


ELEMENT_NAME = {"C": "carbon", "N": "nitrogen", "O": "oxygen",
                "S": "sulfur", "H": "hydrogen"}


def _atom_label(a, group):
    """
    What the pointer shows on an atom.

    Readers hover to find out what they are looking at, so the label names the
    residue or the ligand, the atom, and the element in words — an atom name
    like ND2 means nothing to someone outside structural biology.
    """
    parts = []
    if a.get("resname"):
        parts.append(f"<b>{a['resname']}{a.get('resseq', '')}</b>")
    elif group:
        parts.append(f"<b>{group}</b>")
    nm = a.get("name")
    el = ELEMENT_NAME.get(a.get("element", ""), a.get("element", ""))
    if nm and nm != a.get("element"):
        parts.append(f"atom {nm} ({el})")
    else:
        parts.append(el)
    return "<br>".join(parts)


def _atom_trace(atoms, name, size_scale=1.0, opacity=1.0, legend=True,
                override_color=None):
    return go.Scatter3d(
        x=[a["xyz"][0] for a in atoms],
        y=[a["xyz"][1] for a in atoms],
        z=[a["xyz"][2] for a in atoms],
        mode="markers", name=name,
        marker=dict(
            size=[ELEMENT_SIZE.get(a["element"], 7) * size_scale for a in atoms],
            color=(override_color or
                   [ELEMENT_COLOR.get(a["element"], "#888888") for a in atoms]),
            opacity=opacity,
            line=dict(width=0.5, color="rgba(255,255,255,0.6)"),
        ),
        text=[_atom_label(a, name) for a in atoms],
        hovertemplate="%{text}<extra></extra>",
        showlegend=legend,
    )


def pose_figure(ligand_atoms, residues, hbond_pairs=None, title="",
                receptor=None, dark=False):
    """
    ligand_atoms : list of {xyz, element, name}
    residues     : {label: [atom dicts]} for the key residues
    hbond_pairs  : list of (xyz_a, xyz_b, label) to draw as dashed lines
    """
    fig = go.Figure()

    pal = receptor_palette(receptor)
    res_colors = ([pal["glow"], "#C9A6F0", "#79D7E8", "#F5A05A"] if dark
                  else ["#2E7D32", "#6A1B9A", "#00838F", "#EF6C00"])
    for k, (label, atoms) in enumerate(residues.items()):
        if not atoms:
            continue
        col = res_colors[k % len(res_colors)]
        fig.add_trace(_bond_traces(atoms, col, 5, f"{label}", legend=False))
        fig.add_trace(_atom_trace(atoms, label, size_scale=0.75, opacity=0.95,
                                  override_color=col))
        cen = np.mean([a["xyz"] for a in atoms], axis=0)
        fig.add_trace(go.Scatter3d(
            x=[cen[0]], y=[cen[1]], z=[cen[2]], mode="text",
            text=[label], textposition="top center",
            textfont=dict(size=12, color=col),
            hoverinfo="skip", showlegend=False))
    fg = "#C8D2E0" if dark else "#46506B"

    fig.add_trace(_bond_traces(ligand_atoms, LIGAND_CARBON, 9, "ligand bonds",
                               legend=False))
    fig.add_trace(_atom_trace(ligand_atoms, "ligand", size_scale=1.25))

    for pair in (hbond_pairs or []):
        a, b, lab = pair
        fig.add_trace(go.Scatter3d(
            x=[a[0], b[0]], y=[a[1], b[1]], z=[a[2], b[2]],
            mode="lines", name=lab,
            line=dict(color="#7FB2FF" if dark else "#1565C0", width=5,
                      dash="dash"),
            hovertemplate=f"{lab}<extra></extra>", showlegend=True))

    allxyz = np.array([a["xyz"] for a in ligand_atoms]
                      + [a["xyz"] for atoms in residues.values() for a in atoms])
    cen = allxyz.mean(axis=0)
    rng = max(float(np.ptp(allxyz, axis=0).max()) * 0.5 + 1.2, 6.0)
    ax = dict(showbackground=False, showgrid=False, zeroline=False,
              showticklabels=False, title="")
    fig.update_layout(
        title=dict(text=title, x=0.01, font=dict(size=14, color=fg)),
        scene=dict(
            xaxis=dict(range=[cen[0] - rng, cen[0] + rng], **ax),
            yaxis=dict(range=[cen[1] - rng, cen[1] + rng], **ax),
            zaxis=dict(range=[cen[2] - rng, cen[2] + rng], **ax),
            aspectmode="cube",
            bgcolor="rgba(8,12,22,1)" if dark else "rgba(0,0,0,0)",
            camera=dict(eye=dict(x=1.05, y=1.05, z=0.68)),
        ),
        margin=dict(l=0, r=0, t=34, b=0), height=620,
        legend=dict(orientation="h", y=-0.04, x=0, font=dict(color=fg)),
        paper_bgcolor="rgba(8,12,22,1)" if dark else "rgba(0,0,0,0)",
    )
    return fig


# --------------------------------------------------------------------------
# Receptor-in-membrane context
# --------------------------------------------------------------------------
HYDROPHOBIC = set("ALA VAL LEU ILE PHE MET TRP CYS PRO GLY".split())
MEMBRANE_THICKNESS = 30.0   # A, typical hydrophobic core of a lipid bilayer


def membrane_frame(ca_atoms):
    """
    Estimate the membrane from the receptor's own coordinates.

    The 7TM bundle's long axis is taken as the membrane normal (first
    principal component of the CA cloud). The axis is oriented so that the
    N-terminus points to positive values, which for a class A GPCR is the
    extracellular side. The bilayer is then placed as the 30 A window along
    that axis with the highest fraction of hydrophobic residues.

    This is an estimate from geometry and composition, not an experimental
    membrane position. It is accurate enough to show which face of the
    receptor the ligand enters from, which is the point being made.
    """
    X = np.array([a["xyz"] for a in ca_atoms])
    centre = X.mean(axis=0)
    _, _, vt = np.linalg.svd(X - centre)
    axis = vt[0]
    if (ca_atoms[0]["xyz"] - centre) @ axis < (ca_atoms[-1]["xyz"] - centre) @ axis:
        axis = -axis                      # +axis now points extracellular

    proj = (X - centre) @ axis
    hydro = np.array([a.get("resname", "") in HYDROPHOBIC for a in ca_atoms])
    best_lo, best_frac = None, -1.0
    lo = proj.min()
    while lo <= proj.max() - MEMBRANE_THICKNESS:
        m = (proj >= lo) & (proj <= lo + MEMBRANE_THICKNESS)
        if m.sum() >= 40:
            f = float(hydro[m].mean())
            if f > best_frac:
                best_lo, best_frac = float(lo), f
        lo += 0.5
    if best_lo is None:
        best_lo, best_frac = float(proj.min()), float(hydro.mean())
    return dict(centre=centre, axis=axis, inner=best_lo,
                outer=best_lo + MEMBRANE_THICKNESS,
                hydrophobic_fraction=best_frac, proj=proj)


def _plane(frame, offset, half, color, opacity, name):
    """A square patch perpendicular to the membrane normal."""
    axis = frame["axis"]
    tmp = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(tmp, axis)) > 0.9:
        tmp = np.array([1.0, 0.0, 0.0])
    u = np.cross(axis, tmp); u /= np.linalg.norm(u)
    v = np.cross(axis, u);   v /= np.linalg.norm(v)
    o = frame["centre"] + axis * offset
    pts = [o - u * half - v * half, o + u * half - v * half,
           o + u * half + v * half, o - u * half + v * half]
    P = np.array(pts)
    return go.Mesh3d(
        x=P[:, 0], y=P[:, 1], z=P[:, 2],
        i=[0, 0], j=[1, 2], k=[2, 3],
        color=color, opacity=opacity, name=name,
        hoverinfo="name", showlegend=True, flatshading=True,
    )


def catmull_rom(points, per_segment=8):
    """
    Smooth a CA trace into a continuous curve.

    Joining alpha-carbons with straight segments gives a jagged zig-zag that
    reads as noise. A Catmull-Rom spline through the same points follows the
    helices as a smooth coil, which is what a cartoon representation shows,
    without inventing any atom position: the curve passes exactly through
    every CA.
    """
    P = np.asarray(points, dtype=float)
    if len(P) < 4:
        return P
    ext = np.vstack([P[0], P, P[-1]])
    out = []
    t = np.linspace(0.0, 1.0, per_segment, endpoint=False)[:, None]
    t2, t3 = t * t, t * t * t
    for i in range(len(ext) - 3):
        p0, p1, p2, p3 = ext[i], ext[i + 1], ext[i + 2], ext[i + 3]
        out.append(0.5 * ((2 * p1)
                          + (-p0 + p2) * t
                          + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t2
                          + (-p0 + 3 * p1 - 3 * p2 + p3) * t3))
    out.append(ext[-2][None, :])
    return np.vstack(out)


def _scene(fig, centre, span, axis, side, title, dark=False):
    """Light by default, to sit on a white report page."""
    legend_color = "#C8D2E0" if dark else "#46506B"
    bg = "rgba(8,12,22,1)" if dark else "rgba(255,255,255,1)"
    ax = dict(showbackground=False, showgrid=False, zeroline=False,
              showticklabels=False, title="")
    fig.update_layout(
        title=dict(text=title, x=0.01, font=dict(size=14, color=legend_color)),
        scene=dict(
            xaxis=dict(range=[centre[0] - span, centre[0] + span], **ax),
            yaxis=dict(range=[centre[1] - span, centre[1] + span], **ax),
            zaxis=dict(range=[centre[2] - span, centre[2] + span], **ax),
            aspectmode="cube",
            bgcolor=bg,
            camera=dict(
                up=dict(x=float(axis[0]), y=float(axis[1]), z=float(axis[2])),
                eye=dict(x=float(side[0]) * 1.75, y=float(side[1]) * 1.75,
                         z=float(side[2]) * 1.75),
                center=dict(x=0, y=0, z=0),
            ),
        ),
        margin=dict(l=0, r=0, t=34, b=0), height=660,
        legend=dict(orientation="h", y=-0.03, x=0, font=dict(color=legend_color)),
        paper_bgcolor=bg,
    )
    return fig


def membrane_figure(ca_atoms, ligand_atoms, residues, frame, title="",
                    receptor=None, dark=False):
    """Receptor backbone in its estimated bilayer, with the ligand in place."""
    fig = go.Figure()
    axis, centre = frame["axis"], frame["centre"]
    pal = receptor_palette(receptor)

    X = np.array([a["xyz"] for a in ca_atoms])
    radial = np.linalg.norm((X - centre) - np.outer((X - centre) @ axis, axis), axis=1)
    half = float(max(radial.max() * 1.05, 18.0))

    plane_col = "#5C7FB5" if dark else "#93AFD6"
    plane_op = 0.13 if dark else 0.22
    fig.add_trace(_plane(frame, frame["outer"], half, plane_col, plane_op,
                         "membrane (estimated)"))
    fig.add_trace(_plane(frame, frame["inner"], half, plane_col, plane_op,
                         "membrane (estimated)"))

    curve = catmull_rom(X, per_segment=8)
    # Two passes: a wide, dim stroke behind a bright core, which reads as a
    # solid ribbon rather than a wire at presentation size.
    fig.add_trace(go.Scatter3d(
        x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
        line=dict(color=pal["deep"], width=13), opacity=0.55,
        hoverinfo="skip", showlegend=False))
    fig.add_trace(go.Scatter3d(
        x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
        line=dict(color=pal["main"], width=6),
        name=f"{pal['name']} receptor", hoverinfo="skip"))

    res_colors = (["#7FE3C4", "#C9A6F0", "#79D7E8", "#F5A05A"] if dark
                  else ["#1B7A58", "#6A1B9A", "#00707F", "#C2410C"])
    for k, (label, atoms) in enumerate(residues.items()):
        if not atoms:
            continue
        col = res_colors[k % len(res_colors)]
        fig.add_trace(_bond_traces(atoms, col, 6, label, legend=False))
        fig.add_trace(_atom_trace(atoms, label, size_scale=0.65,
                                  override_color=col))

    lig_col = LIGAND_CARBON if dark else "#C98A00"
    fig.add_trace(_bond_traces(ligand_atoms, lig_col, 10, "ligand bonds",
                               legend=False))
    fig.add_trace(_atom_trace(ligand_atoms, "ligand", size_scale=1.2))

    # Put the labels off to one side so they do not sit on top of the helices.
    tmp = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(tmp, axis)) > 0.9:
        tmp = np.array([1.0, 0.0, 0.0])
    side = np.cross(axis, tmp)
    side /= np.linalg.norm(side)
    for off, txt, anchor in (
            (frame["outer"] + 7, "EXTRACELLULAR<br>adenosine and caffeine arrive here", 1.0),
            (frame["inner"] - 7, "INTRACELLULAR<br>G protein couples here", 1.0)):
        p = centre + axis * off + side * half * anchor
        fig.add_trace(go.Scatter3d(
            x=[p[0]], y=[p[1]], z=[p[2]], mode="text", text=[txt],
            textfont=dict(size=11), hoverinfo="skip", showlegend=False))

    span = float(np.ptp(X, axis=0).max()) * 0.52
    # Look at the receptor side-on with the membrane normal vertical, so the
    # extracellular face sits at the top of the screen where a reader expects
    # the outside of a cell to be.
    return _scene(fig, centre, span, axis, side, title, dark=dark)
