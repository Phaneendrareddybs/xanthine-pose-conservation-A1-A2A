"""
Biological context: what A1 vs A2A selectivity means at the level of brain
regions and neuron types.

Everything in this module is literature, not a result of the docking in this
project. Docking cannot say where a receptor is expressed. The legitimate
chain of reasoning is:

    ligand chemistry  ->  differential affinity at A1 vs A2A   (this project)
    receptor subtype  ->  brain region and neuron type         (literature)
    region + neuron   ->  functional consequence of blockade   (literature)

The module keeps that separation explicit so the two kinds of claim are never
presented as one.
"""

SOURCES = [
    ("Tozzi et al. 2011, J Neurosci 31:1850 - A2A/D2 in medium spiny neurons "
     "and cholinergic interneurons",
     "https://www.jneurosci.org/content/31/5/1850"),
    ("Fukumitsu et al. 2005, J Nucl Med 46:32 - human A1 receptor PET mapping",
     "https://jnm.snmjournals.org/content/46/1/32"),
    ("Elmenhorst et al. 2007, J Neurosci 27:2410 - sleep deprivation increases "
     "A1 binding in human brain",
     "https://www.jneurosci.org/content/27/9/2410"),
    ("Allosteric A2A-D2 interactions in heteromeric complexes, Int J Mol Sci "
     "2021, 22:1719",
     "https://www.mdpi.com/1422-0067/22/4/1719"),
]

# (receptor, G-protein, where, neuron type / synaptic position, what blockade does)
RECEPTOR_BIOLOGY = [
    dict(
        receptor="A1",
        gprotein="Gi/o — inhibitory",
        regions="Widely distributed. Human PET mapping reports highest "
                "distribution volume in striatum and thalamus, moderate in "
                "cerebral cortex and pons, lowest in cerebellum.",
        neurons="Largely presynaptic on excitatory terminals, where it "
                "suppresses neurotransmitter release; also postsynaptic, "
                "hyperpolarising via K+ channels.",
        blockade="Removing A1-mediated presynaptic inhibition raises "
                 "excitatory transmission broadly. A1 signalling tracks "
                 "sleep pressure — A1 binding rises after sleep deprivation "
                 "in human brain — so antagonism here relates to the "
                 "wakefulness effect.",
        color="#2E6FD4",
    ),
    dict(
        receptor="A2A",
        gprotein="Gs/Golf — stimulatory",
        regions="Sharply enriched in striatum: caudate-putamen, nucleus "
                "accumbens, olfactory tubercle. Low elsewhere in brain.",
        neurons="Predominantly postsynaptic on D2-expressing striatopallidal "
                "medium spiny neurons of the indirect pathway; also present "
                "on cholinergic interneurons, where A2A and D2 colocalise.",
        blockade="A2A and D2 are mutually antagonistic in the same cells, so "
                 "blocking A2A relieves its opposition to D2 signalling. This "
                 "striatal action is the one usually invoked for caffeine's "
                 "psychostimulant effect, and is why A2A antagonists are "
                 "pursued in Parkinson's disease.",
        color="#C2410C",
    ),
]


def diagram_html(dark=False):
    """
    The chain diagram, as a standalone HTML document for st.components.v1.html.

    Streamlit's markdown sanitiser strips raw <svg>, so this is rendered in a
    component iframe instead. The iframe has its own document and inherits no
    theme, so colours are passed in explicitly rather than relying on
    currentColor.
    """
    fg = "#E6E6E6" if dark else "#1A1A1A"
    dim = "rgba(230,230,230,0.62)" if dark else "rgba(26,26,26,0.66)"
    faint = "rgba(230,230,230,0.42)" if dark else "rgba(26,26,26,0.45)"
    line = "rgba(230,230,230,0.38)" if dark else "rgba(26,26,26,0.32)"
    panel = "rgba(255,255,255,0.05)" if dark else "rgba(0,0,0,0.035)"
    a1 = "#6FA8FF" if dark else "#2E6FD4"
    a2 = "#FF9152" if dark else "#C2410C"

    def box(x, y, w, h, stroke, fill, dash=""):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        return (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="9" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.4"{d}/>')

    def arrow(x1, y1, x2, y2, col):
        return (f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{col}" '
                f'stroke-width="1.8" marker-end="url(#ar)"/>')

    def col(xb, cx, accent, title, sub, rows, verdict):
        out = [box(xb, 138, 428, 44, accent, _alpha(accent, 0.15)),
               f'<text class="lbl" x="{xb+16}" y="159">{title}</text>',
               f'<text class="bdy" x="{xb+16}" y="175">{sub}</text>']
        y = 212
        for lines in rows:
            out.append(arrow(cx, y - 28, cx, y - 4, accent))
            out.append(box(xb, y, 428, 52, _alpha(accent, 0.38), panel))
            for k, ln in enumerate(lines):
                out.append(f'<text class="bdy" x="{xb+16}" y="{y+21+k*17}">{ln}</text>')
            y += 82
        out.append(arrow(cx, y - 28, cx, y - 4, accent))
        out.append(box(xb, y, 428, 68, _alpha(accent, 0.55), _alpha(accent, 0.09)))
        out.append(f'<text class="lbl" x="{xb+16}" y="{y+21}">{verdict[0]}</text>')
        for k, ln in enumerate(verdict[1:]):
            out.append(f'<text class="bdy" x="{xb+16}" y="{y+38+k*17}">{ln}</text>')
        return "".join(out)

    body = f"""
  <text class="stg" x="16" y="26">THIS PROJECT</text>
  {box(16, 36, 220, 64, line, panel)}
  <text class="lbl" x="32" y="58">Xanthine chemistry</text>
  <text class="bdy" x="32" y="76">methylation at N1 / N3 / N7,</text>
  <text class="bdy" x="32" y="91">pose and contacts in the pocket</text>
  {arrow(242, 68, 296, 68, line)}
  {box(302, 36, 220, 64, line, panel)}
  <text class="lbl" x="318" y="58">Differential affinity</text>
  <text class="bdy" x="318" y="76">how hard each ligand hits</text>
  <text class="bdy" x="318" y="91">A1 versus A2A</text>
  {arrow(528, 68, 582, 68, line)}
  <text class="stg" x="588" y="26">LITERATURE, NOT DOCKING</text>
  {box(588, 36, 376, 64, line, "none", dash="5 4")}
  <text class="bdy" x="604" y="58">Where each subtype sits, and on which neurons,</text>
  <text class="bdy" x="604" y="76">comes from PET, autoradiography and staining —</text>
  <text class="bdy" x="604" y="91">never from a docking score.</text>
  {col(40, 254, a1, "A1 receptor", "Gi/o — inhibitory",
       [["Broad: striatum and thalamus highest,",
         "cortex and pons moderate, cerebellum lowest"],
        ["Mainly presynaptic on excitatory terminals;",
         "suppresses neurotransmitter release"]],
       ["Blocking A1",
        "Lifts the presynaptic brake on excitatory transmission.",
        "A1 binding rises with sleep pressure — tied to wakefulness."])}
  {col(516, 730, a2, "A2A receptor", "Gs/Golf — stimulatory",
       [["Sharply localised: caudate-putamen, nucleus",
         "accumbens, olfactory tubercle. Low elsewhere."],
        ["Postsynaptic on D2-expressing indirect-pathway",
         "medium spiny neurons; also cholinergic interneurons"]],
       ["Blocking A2A",
        "Relieves A2A's antagonism of D2 signalling in the same cells.",
        "The striatal action invoked for caffeine's stimulant effect."])}
"""
    return f"""<!doctype html><html><head><meta charset="utf-8">
<style>
  html,body {{ margin:0; padding:0; background:transparent; }}
  .ttl {{ font:600 15px system-ui,-apple-system,sans-serif; fill:{fg}; }}
  .lbl {{ font:600 12.5px system-ui,-apple-system,sans-serif; fill:{fg}; }}
  .bdy {{ font:11.5px system-ui,-apple-system,sans-serif; fill:{dim}; }}
  .stg {{ font:600 10.5px system-ui,-apple-system,sans-serif; fill:{faint};
          letter-spacing:.09em; }}
</style></head><body>
<svg viewBox="0 0 980 470" width="100%" role="img"
     aria-label="Chain from xanthine chemistry through receptor subtype to brain region, neuron type and functional effect"
     xmlns="http://www.w3.org/2000/svg"
     preserveAspectRatio="xMidYMin meet"
     style="max-width:980px;width:100%;height:auto;display:block;margin:0 auto">
  <defs><marker id="ar" markerWidth="9" markerHeight="9" refX="7" refY="3.2"
     orient="auto"><path d="M0,0 L7,3.2 L0,6.4 z" fill="{line}"/></marker></defs>
  {body}
</svg></body></html>"""


def _alpha(hexcol, a):
    h = hexcol.lstrip("#")
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    return f"rgba({r},{g},{b},{a})"
