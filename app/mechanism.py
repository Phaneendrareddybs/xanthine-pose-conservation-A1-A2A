"""
Animated mechanism model: what happens at the receptor with and without
caffeine present.

Honesty boundary, enforced by how this is drawn and labelled:

  REAL, from this project's files
    - the receptor backbone (CA trace from the prepared structure)
    - the bilayer position estimated from that structure's own geometry
    - the caffeine pose in the pocket (the docked coordinates)

  SCHEMATIC, drawn for explanation only
    - the adenosine molecules moving through the extracellular space
    - the G protein on the intracellular face
    - the activation state and the captions

No chemical reaction is depicted, because none occurs. Caffeine is a
reversible competitive antagonist: it occupies the orthosteric pocket without
activating the receptor, so adenosine cannot bind while it is there. Nothing
is consumed and no covalent bond forms.

Pressing Play walks three captioned stages, so the animation tells the story
rather than just jiggling the markers.
"""
import numpy as np
import plotly.graph_objects as go

from pose3d import receptor_palette, catmull_rom  # noqa: F401

N_FRAMES = 42
N_ADENOSINE = 5
BIND_T = 0.50          # fraction of the run at which adenosine reaches the pocket
RAMP = 7               # frames the G protein takes to light up

G_OFF = (0x9A, 0xA4, 0xB4)
G_ON = (0x1B, 0x9E, 0x6F)

SCENARIOS = {
    "adenosine": dict(
        title="Adenosine alone — the receptor is switched on",
        caffeine=False,
        stages=[
            "1 · Adenosine drifts in from outside the cell",
            "2 · It docks in the pocket — the receptor changes shape",
            "3 · The G protein switches on — the sleep signal is sent",
        ],
    ),
    "caffeine": dict(
        title="Caffeine present — adenosine is locked out",
        caffeine=True,
        stages=[
            "1 · Caffeine is already sitting in the pocket",
            "2 · Adenosine arrives — but the seat is taken",
            "3 · It drifts away. No shape change, so no signal",
        ],
    ),
}


def _mix(a, b, t):
    t = max(0.0, min(1.0, t))
    return "#%02X%02X%02X" % tuple(int(round(a[i] + (b[i] - a[i]) * t))
                                   for i in range(3))


def _orthonormal(axis):
    tmp = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(tmp, axis)) > 0.9:
        tmp = np.array([1.0, 0.0, 0.0])
    u = np.cross(axis, tmp); u /= np.linalg.norm(u)
    v = np.cross(axis, u);   v /= np.linalg.norm(v)
    return u, v


def _approach_paths(pocket, axis, u, v, blocked, n=N_ADENOSINE, steps=N_FRAMES):
    """
    Schematic trajectories for adenosine arriving from the extracellular side.

    Unblocked: the first molecule reaches the pocket at BIND_T and stays there.
    Blocked: every molecule approaches, stalls at the pocket entrance and
    drifts away again, which is what competitive occupancy looks like at this
    level of cartoon.
    """
    rng = np.random.default_rng(7)
    paths = []
    for k in range(n):
        ang = 2 * np.pi * k / n + 0.35
        rad = 12.0 + 4.0 * rng.random()
        start = pocket + axis * (26.0 + 7.0 * rng.random()) \
            + u * rad * np.cos(ang) + v * rad * np.sin(ang)
        pts = []
        for s in range(steps):
            t = s / (steps - 1)
            if blocked:
                # in and back out, stalling short of the pocket
                tt = np.sin(np.pi * t) * 0.78
                stop = pocket + axis * 7.5
                p = start + (stop - start) * tt
            else:
                if k == 0:
                    tt = min(t / BIND_T, 1.0)
                    p = start + (pocket - start) * tt
                else:
                    tt = np.sin(np.pi * t) * 0.55
                    stop = pocket + axis * 10.0
                    p = start + (stop - start) * tt
            pts.append(p)
        paths.append(np.array(pts))
    return paths


def _annotations(text, color):
    """
    Caption plus the two side-of-membrane labels, as paper annotations.

    These were 3D text markers before, which projected straight onto the helix
    bundle and were unreadable. Pinned to the figure instead, they stay in the
    empty margin whatever the camera does. Frames replace the whole annotation
    list, so every frame carries all three.
    """
    side = dict(xref="paper", yref="paper", showarrow=False, xanchor="left",
                font=dict(size=11, color="#6B7488"))
    return [
        dict(text=text, x=0.012, y=0.925, xref="paper", yref="paper",
             showarrow=False, xanchor="left",
             font=dict(size=14, color=color),
             bgcolor="rgba(255,255,255,0.88)", borderpad=5),
        dict(text="↑  OUTSIDE THE CELL", x=0.012, y=0.78, **side),
        dict(text="↓  INSIDE THE CELL", x=0.012, y=0.30, **side),
    ]


def mechanism_figure(ca_atoms, membrane, caffeine_atoms, scenario="adenosine",
                     receptor_label="A1"):
    """Build the animated scene for one scenario."""
    spec = SCENARIOS[scenario]
    blocked = spec["caffeine"]
    stages = spec["stages"]
    axis = membrane["axis"]
    centre = membrane["centre"]
    u, v = _orthonormal(axis)

    X = np.array([a["xyz"] for a in ca_atoms])
    pocket = (np.array([a["xyz"] for a in caffeine_atoms]).mean(axis=0)
              if caffeine_atoms else centre + axis * membrane["outer"])

    radial = np.linalg.norm((X - centre) - np.outer((X - centre) @ axis, axis), axis=1)
    half = float(max(radial.max() * 1.05, 18.0))

    def plane(offset, color, opacity, name, show):
        o = centre + axis * offset
        P = np.array([o - u * half - v * half, o + u * half - v * half,
                      o + u * half + v * half, o - u * half + v * half])
        return go.Mesh3d(x=P[:, 0], y=P[:, 1], z=P[:, 2], i=[0, 0], j=[1, 2],
                         k=[2, 3], color=color, opacity=opacity, name=name,
                         hoverinfo="name", showlegend=show, flatshading=True)

    pal = receptor_palette(receptor_label)
    curve = catmull_rom(X, per_segment=8)
    static = [
        plane(membrane["outer"], "#93AFD6", 0.22, "membrane (estimated)", True),
        plane(membrane["inner"], "#93AFD6", 0.22, "membrane (estimated)", False),
        go.Scatter3d(x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
                     line=dict(color=pal["deep"], width=13), opacity=0.55,
                     hoverinfo="skip", showlegend=False),
        go.Scatter3d(x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
                     line=dict(color=pal["main"], width=6),
                     name=f"{pal['name']} receptor (real structure)",
                     hoverinfo="skip"),
    ]

    if blocked and caffeine_atoms:
        C = np.array([a["xyz"] for a in caffeine_atoms])
        static.append(go.Scatter3d(
            x=C[:, 0], y=C[:, 1], z=C[:, 2], mode="markers",
            marker=dict(size=8, color="#C98A00",
                        line=dict(width=1, color="rgba(255,255,255,0.5)")),
            name="caffeine, docked pose (real)", hoverinfo="skip"))

    # G protein, schematic, clear of the intracellular end of the bundle.
    g = centre + axis * (membrane["inner"] - 11.0)

    def g_trace(frac):
        on = frac > 0.02
        return go.Scatter3d(
            x=[g[0]], y=[g[1]], z=[g[2]], mode="markers+text",
            marker=dict(size=26 + 6 * frac, color=_mix(G_OFF, G_ON, frac),
                        opacity=0.9, line=dict(width=1, color="white")),
            text=["G protein — " + ("SWITCHED ON" if frac > 0.75 else
                                    "switching on…" if on else "not activated")],
            textposition="bottom center",
            textfont=dict(size=11,
                          color="#13805F" if frac > 0.75 else "#6B7488"),
            name="G protein (schematic)", hoverinfo="skip")

    g_idx = len(static)
    static.append(g_trace(0.0))

    paths = _approach_paths(pocket, axis, u, v, blocked)
    aden_idx = len(static)

    bind_frame = int(round(BIND_T * (N_FRAMES - 1)))

    def g_frac(s):
        if blocked:
            return 0.0
        return max(0.0, min(1.0, (s - bind_frame) / float(RAMP)))

    def stage_for(s):
        if blocked:
            return (0 if s < N_FRAMES * 0.28
                    else 1 if s < N_FRAMES * 0.62 else 2)
        return (0 if s < bind_frame
                else 1 if s < bind_frame + RAMP else 2)

    def aden_trace(s):
        P = np.array([p[s] for p in paths])
        d = np.linalg.norm(P - pocket, axis=1)
        bound = d < 2.5
        return go.Scatter3d(
            x=P[:, 0], y=P[:, 1], z=P[:, 2], mode="markers",
            marker=dict(size=[16 if b else 11 for b in bound],
                        color=["#3F51B5" if b else "#7FA8DC" for b in bound],
                        opacity=0.95,
                        line=dict(width=1, color="rgba(255,255,255,0.9)")),
            name="adenosine (schematic)", hoverinfo="name")

    frames = [
        go.Frame(name=str(s),
                 data=[g_trace(g_frac(s)), aden_trace(s)],
                 traces=[g_idx, aden_idx],
                 layout=go.Layout(annotations=_annotations(
                     stages[stage_for(s)],
                     "#13805F" if (not blocked and stage_for(s) == 2)
                     else "#C06000" if (blocked and stage_for(s) == 2)
                     else "#46506B")))
        for s in range(N_FRAMES)
    ]

    fig = go.Figure(data=static + [aden_trace(0)], frames=frames)

    span = float(np.ptp(X, axis=0).max()) * 0.6
    axcfg = dict(showbackground=False, showgrid=False, zeroline=False,
                 showticklabels=False, title="")
    fig.update_layout(
        title=dict(text=spec["title"], x=0.01,
                   font=dict(size=15, color="#12192B")),
        annotations=_annotations(stages[0], "#46506B"),
        scene=dict(
            xaxis=dict(range=[centre[0] - span, centre[0] + span], **axcfg),
            yaxis=dict(range=[centre[1] - span, centre[1] + span], **axcfg),
            zaxis=dict(range=[centre[2] - span, centre[2] + span], **axcfg),
            aspectmode="cube",
            bgcolor="rgba(255,255,255,1)",
            camera=dict(up=dict(x=float(axis[0]), y=float(axis[1]), z=float(axis[2])),
                        eye=dict(x=float(u[0]) * 1.8, y=float(u[1]) * 1.8,
                                 z=float(u[2]) * 1.8),
                        center=dict(x=0, y=0, z=0)),
        ),
        margin=dict(l=0, r=0, t=40, b=0), height=660,
        legend=dict(orientation="h", y=-0.02, x=0,
                    font=dict(color="#46506B")),
        paper_bgcolor="rgba(255,255,255,1)",
        updatemenus=[dict(
            type="buttons", direction="right", showactive=False,
            x=0.012, y=0.10, xanchor="left", pad=dict(r=6, t=4),
            bgcolor="#F1EFE8", bordercolor="#D9D5C9", borderwidth=1,
            font=dict(size=13, color="#12192B"),
            buttons=[
                dict(label="▶  Play", method="animate",
                     args=[None, dict(frame=dict(duration=110, redraw=True),
                                      fromcurrent=True,
                                      mode="immediate",
                                      transition=dict(duration=0))]),
                dict(label="❚❚  Pause", method="animate",
                     args=[[None], dict(frame=dict(duration=0, redraw=False),
                                        mode="immediate",
                                        transition=dict(duration=0))]),
                dict(label="↺  Restart", method="animate",
                     args=[[str(0)], dict(frame=dict(duration=0, redraw=True),
                                          mode="immediate",
                                          transition=dict(duration=0))]),
            ])],
        sliders=[dict(
            active=0, x=0.012, y=0.0, len=0.6, pad=dict(t=0, b=4),
            currentvalue=dict(visible=False),
            tickcolor="rgba(0,0,0,0)",
            font=dict(size=1, color="rgba(0,0,0,0)"),
            steps=[dict(method="animate", label="",
                        args=[[str(s)], dict(frame=dict(duration=0, redraw=True),
                                             mode="immediate",
                                             transition=dict(duration=0))])
                   for s in range(N_FRAMES)])],
    )
    return fig


# ---------------------------------------------------------------------------
# Two panels, one Play button
# ---------------------------------------------------------------------------
#
# Two separate figures each carry their own animation controls, so comparing
# them means pressing Play twice and the panels drift out of step. Building
# both as 3D subplots of ONE figure gives a single set of controls that drives
# every frame in both scenes at once.

def _panel_parts(ca_atoms, membrane, caffeine_atoms, scenario, receptor_label):
    """Static traces and the two per-frame trace builders for one panel."""
    spec = SCENARIOS[scenario]
    blocked = spec["caffeine"]
    axis = membrane["axis"]
    centre = membrane["centre"]
    u, v = _orthonormal(axis)

    X = np.array([a["xyz"] for a in ca_atoms])
    pocket = (np.array([a["xyz"] for a in caffeine_atoms]).mean(axis=0)
              if caffeine_atoms else centre + axis * membrane["outer"])
    radial = np.linalg.norm((X - centre) - np.outer((X - centre) @ axis, axis),
                            axis=1)
    half = float(max(radial.max() * 1.05, 18.0))

    def plane(offset, show):
        o = centre + axis * offset
        P = np.array([o - u * half - v * half, o + u * half - v * half,
                      o + u * half + v * half, o - u * half + v * half])
        return go.Mesh3d(x=P[:, 0], y=P[:, 1], z=P[:, 2], i=[0, 0], j=[1, 2],
                         k=[2, 3], color="#93AFD6", opacity=0.22,
                         name="membrane (estimated)", hoverinfo="name",
                         showlegend=show, flatshading=True)

    pal = receptor_palette(receptor_label)
    curve = catmull_rom(X, per_segment=8)
    static = [
        plane(membrane["outer"], False),
        plane(membrane["inner"], False),
        go.Scatter3d(x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
                     line=dict(color=pal["deep"], width=13), opacity=0.55,
                     hoverinfo="skip", showlegend=False),
        go.Scatter3d(x=curve[:, 0], y=curve[:, 1], z=curve[:, 2], mode="lines",
                     line=dict(color=pal["main"], width=6),
                     name=f"{pal['name']} receptor", hoverinfo="skip",
                     showlegend=True),
    ]
    if blocked and caffeine_atoms:
        C = np.array([a["xyz"] for a in caffeine_atoms])
        static.append(go.Scatter3d(
            x=C[:, 0], y=C[:, 1], z=C[:, 2], mode="markers",
            marker=dict(size=8, color="#C98A00",
                        line=dict(width=1, color="rgba(255,255,255,0.5)")),
            name="caffeine, docked pose (real)", hoverinfo="skip",
            showlegend=True))

    g = centre + axis * (membrane["inner"] - 11.0)

    def g_trace(frac):
        on = frac > 0.02
        return go.Scatter3d(
            x=[g[0]], y=[g[1]], z=[g[2]], mode="markers+text",
            marker=dict(size=24 + 6 * frac, color=_mix(G_OFF, G_ON, frac),
                        opacity=0.9, line=dict(width=1, color="white")),
            text=["G protein — " + ("SWITCHED ON" if frac > 0.75 else
                                    "switching on…" if on else "not activated")],
            textposition="bottom center",
            textfont=dict(size=10,
                          color="#13805F" if frac > 0.75 else "#6B7488"),
            name="G protein (schematic)", hoverinfo="skip", showlegend=False)

    paths = _approach_paths(pocket, axis, u, v, blocked)

    def aden_trace(s):
        P = np.array([p[s] for p in paths])
        d = np.linalg.norm(P - pocket, axis=1)
        bound = d < 2.5
        return go.Scatter3d(
            x=P[:, 0], y=P[:, 1], z=P[:, 2], mode="markers",
            marker=dict(size=[15 if b else 10 for b in bound],
                        color=["#3F51B5" if b else "#7FA8DC" for b in bound],
                        opacity=0.95,
                        line=dict(width=1, color="rgba(255,255,255,0.9)")),
            name="adenosine (schematic)", hoverinfo="name", showlegend=False)

    span = float(np.ptp(X, axis=0).max()) * 0.6
    axcfg = dict(showbackground=False, showgrid=False, zeroline=False,
                 showticklabels=False, title="")
    scene = dict(
        xaxis=dict(range=[centre[0] - span, centre[0] + span], **axcfg),
        yaxis=dict(range=[centre[1] - span, centre[1] + span], **axcfg),
        zaxis=dict(range=[centre[2] - span, centre[2] + span], **axcfg),
        aspectmode="cube", bgcolor="rgba(255,255,255,1)",
        camera=dict(
            up=dict(x=float(axis[0]), y=float(axis[1]), z=float(axis[2])),
            eye=dict(x=float(u[0]) * 1.8, y=float(u[1]) * 1.8,
                     z=float(u[2]) * 1.8),
            center=dict(x=0, y=0, z=0)),
    )
    return dict(static=static, g_trace=g_trace, aden_trace=aden_trace,
                scene=scene, blocked=blocked, stages=spec["stages"],
                title=spec["title"])


def mechanism_pair_figure(panels, height=720):
    """
    Two mechanism scenes side by side under one set of animation controls.

    `panels` is a list of two dicts: ca_atoms, membrane, caffeine_atoms,
    scenario, receptor_label, heading (what to print above that panel).
    """
    from plotly.subplots import make_subplots

    parts = [_panel_parts(p["ca_atoms"], p["membrane"], p["caffeine_atoms"],
                          p["scenario"], p["receptor_label"]) for p in panels]

    fig = make_subplots(rows=1, cols=2,
                        specs=[[{"type": "scene"}, {"type": "scene"}]],
                        horizontal_spacing=0.04)

    idx, g_idx, aden_idx = 0, [], []
    # Suppress duplicate legend entries by NAME, not by column: the caffeine
    # entry may exist only in the right panel, and keying off the column
    # dropped it from the legend entirely.
    seen = set()
    for col, part in enumerate(parts, start=1):
        for tr in part["static"]:
            if tr.showlegend:
                if tr.name in seen:
                    tr.showlegend = False
                else:
                    seen.add(tr.name)
            fig.add_trace(tr, row=1, col=col)
            idx += 1
        fig.add_trace(part["g_trace"](0.0), row=1, col=col)
        g_idx.append(idx); idx += 1
        fig.add_trace(part["aden_trace"](0), row=1, col=col)
        aden_idx.append(idx); idx += 1

    scenes = ["scene", "scene2"]
    bind_frame = int(round(BIND_T * (N_FRAMES - 1)))

    def g_frac(part, s):
        if part["blocked"]:
            return 0.0
        return max(0.0, min(1.0, (s - bind_frame) / float(RAMP)))

    def stage_for(part, s):
        if part["blocked"]:
            return (0 if s < N_FRAMES * 0.28
                    else 1 if s < N_FRAMES * 0.62 else 2)
        return (0 if s < bind_frame else 1 if s < bind_frame + RAMP else 2)

    # Panel headings, stage captions and the side-of-membrane labels, all as
    # paper annotations so nothing lands on top of a helix bundle.
    X_LEFT, X_RIGHT = 0.008, 0.535

    def annotations(frame=None):
        out = []
        for part, p, x0 in zip(parts, panels, (X_LEFT, X_RIGHT)):
            out.append(dict(text=f"<b>{p['heading']}</b>", x=x0, y=1.045,
                            xref="paper", yref="paper", showarrow=False,
                            xanchor="left",
                            font=dict(size=15, color="#12192B")))
            out.append(dict(text=part["title"], x=x0, y=0.985,
                            xref="paper", yref="paper", showarrow=False,
                            xanchor="left",
                            font=dict(size=12, color="#6B7488")))
            s = 0 if frame is None else frame
            k = stage_for(part, s)
            col = ("#13805F" if (not part["blocked"] and k == 2)
                   else "#C06000" if (part["blocked"] and k == 2)
                   else "#46506B")
            out.append(dict(text=part["stages"][k], x=x0, y=0.905,
                            xref="paper", yref="paper", showarrow=False,
                            xanchor="left", font=dict(size=13, color=col),
                            bgcolor="rgba(255,255,255,0.88)", borderpad=4))
            for txt, yy in (("↑  OUTSIDE THE CELL", 0.74),
                            ("↓  INSIDE THE CELL", 0.26)):
                out.append(dict(text=txt, x=x0, y=yy, xref="paper",
                                yref="paper", showarrow=False, xanchor="left",
                                font=dict(size=10, color="#6B7488")))
        return out

    frames = []
    for s in range(N_FRAMES):
        data, traces = [], []
        for i, part in enumerate(parts):
            gt = part["g_trace"](g_frac(part, s))
            at = part["aden_trace"](s)
            gt.scene = scenes[i]
            at.scene = scenes[i]
            data += [gt, at]
            traces += [g_idx[i], aden_idx[i]]
        frames.append(go.Frame(name=str(s), data=data, traces=traces,
                               layout=go.Layout(annotations=annotations(s))))
    fig.frames = frames

    fig.update_layout(
        annotations=annotations(None),
        scene=parts[0]["scene"], scene2=parts[1]["scene"],
        margin=dict(l=0, r=0, t=66, b=0), height=height,
        paper_bgcolor="rgba(255,255,255,1)",
        legend=dict(orientation="h", y=-0.03, x=0,
                    font=dict(color="#46506B")),
        updatemenus=[dict(
            type="buttons", direction="right", showactive=False,
            x=0.008, y=0.07, xanchor="left", pad=dict(r=6, t=4),
            bgcolor="#F1EFE8", bordercolor="#D9D5C9", borderwidth=1,
            font=dict(size=13, color="#12192B"),
            buttons=[
                dict(label="▶  Play both", method="animate",
                     args=[None, dict(frame=dict(duration=110, redraw=True),
                                      fromcurrent=True, mode="immediate",
                                      transition=dict(duration=0))]),
                dict(label="❚❚  Pause", method="animate",
                     args=[[None], dict(frame=dict(duration=0, redraw=False),
                                        mode="immediate",
                                        transition=dict(duration=0))]),
                dict(label="↺  Restart", method="animate",
                     args=[["0"], dict(frame=dict(duration=0, redraw=True),
                                       mode="immediate",
                                       transition=dict(duration=0))]),
            ])],
        sliders=[dict(
            active=0, x=0.008, y=0.0, len=0.55, pad=dict(t=0, b=4),
            currentvalue=dict(visible=False), tickcolor="rgba(0,0,0,0)",
            font=dict(size=1, color="rgba(0,0,0,0)"),
            steps=[dict(method="animate", label="",
                        args=[[str(s)], dict(frame=dict(duration=0, redraw=True),
                                             mode="immediate",
                                             transition=dict(duration=0))])
                   for s in range(N_FRAMES)])],
    )
    return fig
