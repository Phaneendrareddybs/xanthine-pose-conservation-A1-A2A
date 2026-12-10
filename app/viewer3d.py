"""
The 3D views, as self-contained HTML for streamlit.components.v1.html.

Everything the browser needs is written into the string: the receptor
coordinates, the docked pose, the pocket residue list and the measured
contact geometry. The only thing fetched over the network is 3Dmol.js
itself, from a CDN, with two fallbacks.

Nothing here invents coordinates. The one thing that is not measured data is
the straight approach path the ligand travels in the animation, which is an
illustration and is labelled as one on the page: docking produces an end
point, not a route.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))

RECEPTOR_COLORS = {"A1": "#4A9BE8", "A2A": "#2FBE92"}
KEY_RESIDUES = {
    "A1":  {"asn": 254, "phe": 171, "leu": 250},
    "A2A": {"asn": 253, "phe": 168, "leu": 249},
}
RING_NAMES = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
RECEPTOR_FILE = {
    ("A1", "alphafold"):  "A1_AlphaFold_clean.pdb",
    ("A1", "xray"):       "A1_Experimental_5N2S_clean.pdb",
    ("A2A", "alphafold"): "A2A_AlphaFold_clean.pdb",
    ("A2A", "xray"):      "A2A_Experimental_5MZP_clean.pdb",
}

# A copy dropped at lib/3Dmol-min.js is used first, so the app can be made fully
# offline without touching this file. 3Dmol.js is BSD-3-Clause, so redistributing
# it is allowed provided its copyright notice travels with it — see README.
_CDN = [
    # Streamlit serves this repository's static/ folder at /app/static/ once
    # enableStaticServing is on (it is, in .streamlit/config.toml). That is the
    # only way a components iframe can reach a file from the repository.
    "/app/static/3Dmol-min.js",
    "static/3Dmol-min.js",
    "lib/3Dmol-min.js",
    "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js",
    "https://cdn.jsdelivr.net/npm/3dmol@2/build/3Dmol-min.js",
    "https://unpkg.com/3dmol@2.4.2/build/3Dmol-min.js",
]

_LOADER = """
<script>
const SOURCES = %s;
function webglOK(){
  try {
    const c = document.createElement("canvas");
    return !!(c.getContext("webgl2") || c.getContext("webgl") || c.getContext("experimental-webgl"));
  } catch(e){ return false; }
}
function fail(box, title, detail){
  box.innerHTML = '<div class="err"><b>' + title + '</b><br>' + detail
    + '<br><span style="opacity:.75;font-size:11px">3Dmol '
    + (window.$3Dmol ? ($3Dmol.version || "loaded") : "not loaded")
    + " \u00b7 WebGL " + (webglOK() ? "available" : "NOT available") + "</span></div>";
}
function load3Dmol(then){
  if(window.$3Dmol) return then(true);
  (function next(i){
    if(i >= SOURCES.length) return then(false);
    const s = document.createElement("script");
    s.src = SOURCES[i];
    s.onload = () => window.$3Dmol ? then(true) : next(i+1);
    s.onerror = () => next(i+1);
    document.head.appendChild(s);
  })(0);
}
</script>
""" % json.dumps(_CDN)

_SHELL = """<!doctype html><html><head><meta charset="utf-8">
<style>
 html,body{margin:0;padding:0;background:%(bg)s;
   font:13px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",system-ui,sans-serif;color:%(ink)s}
 #box{position:relative;width:100%%;height:%(h)dpx;border-radius:8px;overflow:hidden;background:%(bg)s}
 .bar{display:flex;flex-wrap:wrap;gap:7px;align-items:center;padding:0 0 8px}
 button{appearance:none;border:1px solid %(rule)s;background:%(panel)s;color:%(ink)s;
   font:500 12px inherit;padding:6px 11px;border-radius:6px;cursor:pointer}
 button:hover{background:%(hover)s}
 button.go{background:%(ink)s;color:%(bg)s;border-color:%(ink)s}
 button[aria-pressed=false]{opacity:.5}
 .phase{position:absolute;left:10px;top:9px;z-index:3;font:500 11px ui-monospace,monospace;
   letter-spacing:.05em;text-transform:uppercase;color:%(muted)s;pointer-events:none}
 .warn{position:absolute;left:10px;right:10px;bottom:10px;z-index:3;padding:8px 11px;border-radius:6px;
   font-size:12px;background:%(warnbg)s;color:%(warn)s;border:1px solid %(warn)s;pointer-events:none}
 .legend{display:flex;flex-wrap:wrap;gap:5px 15px;font-size:11.5px;color:%(muted)s;padding-top:8px}
 .legend span{display:inline-flex;align-items:center;gap:5px}
 .sw{width:11px;height:11px;border-radius:3px;display:inline-block}
 .err{padding:18px;color:%(warn)s;font-size:13px;line-height:1.55}
 .err b{font-size:14.5px}
</style></head><body>%(body)s</body></html>"""


def _theme(dark):
    if dark:
        return dict(bg="#0d141a", panel="#16212a", hover="#1d2a34", ink="#e3eaee",
                    muted="#9aabb6", rule="#2a3943", warn="#e8897c", warnbg="#361c19")
    return dict(bg="#eef3f6", panel="#ffffff", hover="#e4ebef", ink="#15212b",
                muted="#56656f", rule="#d6dee3", warn="#a4342a", warnbg="#f8e9e7")


# ---------------------------------------------------------------- ligands

def ligand_sdf(name):
    with open(os.path.join(ROOT, "data", "ligands", f"{name}.sdf")) as fh:
        return fh.read()


def donor_atoms(sdf_text):
    """Index pairs (N, H) of every N-H in the molecule, from the SDF bond block.

    Read from the file, not assumed: this is what makes a xanthine able to
    donate a hydrogen bond as well as accept one.
    """
    lines = sdf_text.splitlines()
    n_atoms, n_bonds = int(lines[3][0:3]), int(lines[3][3:6])
    elements = [lines[4 + i][31:34].strip() for i in range(n_atoms)]
    pairs = []
    for i in range(n_bonds):
        row = lines[4 + n_atoms + i]
        a, b = int(row[0:3]), int(row[3:6])
        for x, y in ((a, b), (b, a)):
            if elements[x - 1] == "N" and elements[y - 1] == "H":
                pairs.append([x - 1, y - 1])
    return pairs


def ligand_view(name, free_position, dark=False, height=230):
    sdf = ligand_sdf(name)
    pairs = donor_atoms(sdf)
    t = _theme(dark)
    body = f"""<div id="box"></div>{_LOADER}
<script>
const SDF = {json.dumps(sdf)}, PAIRS = {json.dumps(pairs)}, LAB = {json.dumps(free_position)};
load3Dmol(ok => {{
  const box = document.getElementById("box");
  if(!ok){{ fail(box, "The 3D library did not load.",
    "3Dmol.js comes from a CDN. Drop a copy at lib/3Dmol-min.js to work offline."); return; }}
  if(!webglOK()){{ fail(box, "This browser has 3D graphics (WebGL) switched off.",
    "Turn hardware acceleration on, or open the app in another browser."); return; }}
  const v = $3Dmol.createViewer(box, {{backgroundColor: "{t['bg']}"}});
  v.addModel(SDF, "sdf");
  v.setStyle({{}}, {{stick:{{radius:0.14,colorscheme:"yellowCarbon"}},
                   sphere:{{scale:0.22,colorscheme:"yellowCarbon"}}}});
  if(PAIRS.length){{
    const idx = [].concat.apply([], PAIRS);
    v.setStyle({{index: idx}}, {{stick:{{radius:0.2,color:"#1d7a4c"}},
                               sphere:{{scale:0.3,color:"#1d7a4c"}}}});
    if(LAB) v.addLabel(LAB + "\\u2013H", {{fontSize:11, backgroundColor:"#1d7a4c",
      backgroundOpacity:0.85, fontColor:"white", borderThickness:0, inFront:true}},
      {{index: PAIRS[0][0]}});
  }}
  v.zoomTo(); v.render(); v.spin("y", 0.4);
}});
</script>"""
    return _SHELL % dict(t, h=height, body=body)


# ---------------------------------------------------------------- pocket

def _atoms(path, want=("ATOM",)):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(want):
                element = (line[76:78].strip() or line[12:16].strip()[:1])
                if element == "H":
                    continue
                out.append(line.rstrip("\n"))
    return out


def _xyz(line):
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def _mean(points):
    n = len(points)
    return tuple(sum(p[i] for p in points) / n for i in range(3))


def _pose_model(path, model):
    """The requested MODEL of a Vina output, as HETATM lines named LIG."""
    out, inside = [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                inside = (line.split()[1] == str(model))
            elif line.startswith("ENDMDL"):
                if inside:
                    break
            elif inside and line.startswith(("ATOM", "HETATM")):
                token = line[76:80].strip()
                element = token[0] if token else line[12:16].strip()[0]
                if element == "H":
                    continue
                out.append("HETATM%5d %-4s LIG X 900    %s  1.00  0.00          %2s"
                           % (len(out) + 1, line[12:16].strip()[:4], line[30:54], element))
    return out


def pocket_scene(row, protocol, dark=False, height=560):
    """Everything the pocket view needs, measured from the same files the
    contact analysis read. `row` is one record of h4_contacts_{protocol}.csv."""
    receptor, source, ligand = row["receptor"], row["source"], row["ligand"]
    keys = KEY_RESIDUES[receptor]
    rec_lines = _atoms(os.path.join(ROOT, "data", "receptors",
                                    RECEPTOR_FILE[(receptor, source)]))

    suffix = "_focused" if protocol == "focused" else ""
    pose_path = os.path.join(ROOT, "data", "poses",
                             f"{receptor}_{source}_{ligand}{suffix}.pdbqt")
    pose_lines = _pose_model(pose_path, int(row["mode_used"]))
    pose_xyz = [_xyz(l) for l in pose_lines]

    near = set()
    for line in rec_lines:
        a = _xyz(line)
        if any((a[0] - c[0]) ** 2 + (a[1] - c[1]) ** 2 + (a[2] - c[2]) ** 2 < 110
               for c in pose_xyz):
            near.add(int(line[22:26]))

    phe_ring = _mean([_xyz(l) for l in rec_lines
                      if int(l[22:26]) == keys["phe"] and l[12:16].strip() in RING_NAMES])
    asn_side = _mean([_xyz(l) for l in rec_lines
                      if int(l[22:26]) == keys["asn"] and l[12:16].strip() in ("OD1", "ND2", "CG")])
    site = tuple((phe_ring[i] + asn_side[i]) / 2 for i in range(3))
    com = _mean([_xyz(l) for l in rec_lines])
    v = [site[i] - com[i] for i in range(3)]
    norm = math.sqrt(sum(c * c for c in v)) or 1.0
    outward = [c / norm for c in v]

    # the ligand's fused-ring centroid: heavy atoms with 2 or more heavy
    # neighbours, which excludes the methyls and the carbonyl oxygens
    def neighbours(p):
        return sum(1 for q in pose_xyz if q is not p and
                   (p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2 < 1.75 ** 2)
    lig_ring = _mean([p for p in pose_xyz if neighbours(p) >= 2])

    names = [l[12:16].strip() for l in pose_lines]
    hbonds = []
    # an empty hbond_pairs cell comes back from pandas as NaN, which is a float
    # and is truthy, so test the type rather than the truthiness
    pairs_text = row.get("hbond_pairs")
    if not isinstance(pairs_text, str):
        pairs_text = ""
    for part in pairs_text.split(";"):
        part = part.strip()
        if not part:
            continue
        pair, dist = part.rsplit(" ", 1)
        rec_name, lig_name = pair.split("-")
        a = next((_xyz(l) for l in rec_lines
                  if int(l[22:26]) == keys["asn"] and l[12:16].strip() == rec_name), None)
        b = next((pose_xyz[i] for i, nm in enumerate(names) if nm == lig_name), None)
        if a and b:
            hbonds.append({"a": list(a), "b": list(b), "d": dist})

    return {
        "receptor_pdb": "\n".join(rec_lines) + "\nEND",
        "pose_pdb": "\n".join(pose_lines) + "\nEND",
        "pocket_resi": sorted(near),
        "keys": keys,
        "outward": outward,
        "colour": RECEPTOR_COLORS[receptor],
        "lig_ring": list(lig_ring),
        "phe_ring": list(phe_ring),
        "hbonds": hbonds,
        "dark": dark,
        "height": height,
    }


def pocket_view(scene, met, warning=None):
    """`met` carries the three criterion booleans, so a contact is drawn only
    where it was actually measured to be there."""
    t = _theme(scene["dark"])
    payload = dict(scene)
    payload.pop("dark"); payload.pop("height")
    payload["met"] = met
    body = f"""
<div class="bar">
  <button class="go" id="play">&#9654; Play approach</button>
  <button id="spin" aria-pressed="false">Orbit</button>
  <button id="surf" aria-pressed="true">Pocket surface</button>
</div>
<div id="box"><div id="gl" style="position:absolute;inset:0"></div><div class="phase" id="phase"></div>{
  '<div class="warn">' + warning + '</div>' if warning else ''}</div>
<div class="legend">
  <span><i class="sw" style="background:{scene['colour']}"></i>Receptor</span>
  <span><i class="sw" style="background:#c8a25a"></i>Ligand</span>
  <span><i class="sw" style="background:#e8b23a"></i>Measured hydrogen bond</span>
  <span><i class="sw" style="background:#9b6fd4"></i>Measured &#960;-stack</span>
</div>
{_LOADER}
<script>
const S = {json.dumps(payload)};
let v = null, lig = null, atoms = null, timer = null, spinning = false, surfOn = true;
const LIGSTYLE = {{stick:{{radius:0.21,colorscheme:"yellowCarbon"}},
                  sphere:{{scale:0.26,colorscheme:"yellowCarbon"}}}};
const phase = t => document.getElementById("phase").textContent = t;

function parse(txt){{
  return txt.split("\\n").filter(l => l.startsWith("HETATM")).map(l => ({{
    head: l.slice(0,30), tail: l.slice(54),
    x: parseFloat(l.slice(30,38)), y: parseFloat(l.slice(38,46)), z: parseFloat(l.slice(46,54))}}));
}}
function shifted(off){{
  const n = x => x.toFixed(3).padStart(8);
  return atoms.map(a => a.head + n(a.x + S.outward[0]*off) + n(a.y + S.outward[1]*off)
                              + n(a.z + S.outward[2]*off) + a.tail).join("\\n") + "\\nEND";
}}
function setLigand(off){{
  if(lig) v.removeModel(lig);
  lig = v.addModel(shifted(off), "pdb");
  lig.setStyle({{}}, LIGSTYLE);
  v.render();
}}
function build(){{
  v.clear(); v.removeAllSurfaces(); v.removeAllLabels(); v.removeAllShapes();
  lig = null;
  const rec = v.addModel(S.receptor_pdb, "pdb");
  rec.setStyle({{}}, {{cartoon:{{color:S.colour, opacity:0.95, thickness:0.32, arrows:true}}}});
  // GLModel has no addStyle: the third argument of setStyle is what adds a
  // style on top of the one already set, rather than replacing it.
  rec.setStyle({{resi:[S.keys.asn, S.keys.phe, S.keys.leu]}},
               {{stick:{{radius:0.19, colorscheme:"whiteCarbon"}}}}, true);
  setLigand(0);
  v.zoomTo({{model:lig}}); v.zoom(0.42); v.render();   // structure on screen from here
  phase("docked pose");
  try {{
    [["ASN",S.keys.asn],["PHE",S.keys.phe],["LEU",S.keys.leu]].forEach(([nm,ri]) =>
      v.addLabel(nm+ri, {{fontSize:11, backgroundColor:S.colour, backgroundOpacity:0.9,
        fontColor:"white", borderThickness:0, inFront:true}}, {{resi:ri, atom:"CA"}}));
    v.render();
  }} catch(e) {{}}
  // the surface comes last on purpose: if it will not compute, the structure stays visible
  if(surfOn){{
    try {{
      const pr = v.addSurface($3Dmol.SurfaceType.MS, {{opacity:0.6, color:S.colour}},
                              {{resi:S.pocket_resi}}, {{resi:S.pocket_resi}});
      if(pr && pr.then) pr.then(() => v.render(), () => {{}});
      else v.render();
    }} catch(e) {{}}
  }}
  if(spinning) v.spin("y", 0.35);
}}
function contacts(){{
  const p = a => ({{x:a[0], y:a[1], z:a[2]}});
  const mid = (a,b) => ({{x:(a[0]+b[0])/2, y:(a[1]+b[1])/2, z:(a[2]+b[2])/2}});
  if(S.met.hbond) S.hbonds.forEach(h => {{
    v.addCylinder({{start:p(h.a), end:p(h.b), radius:0.07, dashed:true,
                   fromCap:1, toCap:1, color:"#e8b23a"}});
    v.addLabel(h.d + " \\u00c5", {{fontSize:10, backgroundColor:"#e8b23a", backgroundOpacity:0.9,
      fontColor:"#1b1402", borderThickness:0, inFront:true, position: mid(h.a, h.b)}});
  }});
  if(S.met.pistack){{
    v.addCylinder({{start:p(S.lig_ring), end:p(S.phe_ring), radius:0.07, dashed:true,
                   fromCap:1, toCap:1, color:"#9b6fd4"}});
    v.addLabel("\\u03c0 " + S.met.pistack_dist + " \\u00c5", {{fontSize:10, backgroundColor:"#9b6fd4",
      backgroundOpacity:0.9, fontColor:"white", borderThickness:0, inFront:true,
      position: mid(S.lig_ring, S.phe_ring)}});
  }}
  v.render();
}}
function play(){{
  if(timer) clearInterval(timer);
  build();
  if(!v || !lig) return;
  const START = 26, DURATION = 3600;   // angstrom, milliseconds
  const t0 = Date.now();
  let busy = false;
  v.zoomTo({{model:lig}}); v.zoom(0.30); v.render();
  // Timed off the clock, not off a frame count, so the run takes the same
  // 3.6 s whether the machine draws it in 10 frames or 200.
  timer = setInterval(() => {{
    if(busy) return;                   // a slow frame must not pile up
    busy = true;
    try {{
      const t = Math.min(1, (Date.now() - t0) / DURATION);
      const e = 1 - Math.pow(1 - t, 3);
      setLigand(START * (1 - e));
      if(t >= 1){{
        clearInterval(timer); timer = null;
        phase(S.met.in_site ? "docked \u2014 measured contacts" : "settled outside the site");
        contacts();
        v.zoomTo({{model:lig}}); v.zoom(0.45); v.render();
      }} else {{
        phase(t < 0.9 ? "approaching \u00b7 " + (START*(1-e)).toFixed(1) + " \u00c5 out"
                      : "settling into the pose");
      }}
    }} catch(err) {{
      clearInterval(timer); timer = null;
      fail(document.getElementById("box"), "The approach animation stopped.",
           String(err && err.message || err));
    }} finally {{ busy = false; }}
  }}, 40);
}}
load3Dmol(ok => {{
  const box = document.getElementById("box");
  if(!ok){{ fail(box, "The 3D library did not load.",
    "3Dmol.js comes from a CDN. Drop a copy at lib/3Dmol-min.js to work offline."); return; }}
  if(!webglOK()){{ fail(box, "This browser has 3D graphics (WebGL) switched off.",
    "Turn hardware acceleration on, or open the app in another browser."); return; }}
  const v = $3Dmol.createViewer(box, {{backgroundColor: "{t['bg']}"}});
  v.addModel(SDF, "sdf");
  v.setStyle({{}}, {{stick:{{radius:0.14,colorscheme:"yellowCarbon"}},
                   sphere:{{scale:0.22,colorscheme:"yellowCarbon"}}}});
  if(PAIRS.length){{
    const idx = [].concat.apply([], PAIRS);
    v.setStyle({{index: idx}}, {{stick:{{radius:0.2,color:"#1d7a4c"}},
                               sphere:{{scale:0.3,color:"#1d7a4c"}}}});
    if(LAB) v.addLabel(LAB + "\\u2013H", {{fontSize:11, backgroundColor:"#1d7a4c",
      backgroundOpacity:0.85, fontColor:"white", borderThickness:0, inFront:true}},
      {{index: PAIRS[0][0]}});
  }}
  v.zoomTo(); v.render(); v.spin("y", 0.4);
}});
</script>"""
    return _SHELL % dict(t, h=height, body=body)


# ---------------------------------------------------------------- pocket

def _atoms(path, want=("ATOM",)):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(want):
                element = (line[76:78].strip() or line[12:16].strip()[:1])
                if element == "H":
                    continue
                out.append(line.rstrip("\n"))
    return out


def _xyz(line):
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def _mean(points):
    n = len(points)
    return tuple(sum(p[i] for p in points) / n for i in range(3))


def _pose_model(path, model):
    """The requested MODEL of a Vina output, as HETATM lines named LIG."""
    out, inside = [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                inside = (line.split()[1] == str(model))
            elif line.startswith("ENDMDL"):
                if inside:
                    break
            elif inside and line.startswith(("ATOM", "HETATM")):
                token = line[76:80].strip()
                element = token[0] if token else line[12:16].strip()[0]
                if element == "H":
                    continue
                out.append("HETATM%5d %-4s LIG X 900    %s  1.00  0.00          %2s"
                           % (len(out) + 1, line[12:16].strip()[:4], line[30:54], element))
    return out


def pocket_scene(row, protocol, dark=False, height=560):
    """Everything the pocket view needs, measured from the same files the
    contact analysis read. `row` is one record of h4_contacts_{protocol}.csv."""
    receptor, source, ligand = row["receptor"], row["source"], row["ligand"]
    keys = KEY_RESIDUES[receptor]
    rec_lines = _atoms(os.path.join(ROOT, "data", "receptors",
                                    RECEPTOR_FILE[(receptor, source)]))

    suffix = "_focused" if protocol == "focused" else ""
    pose_path = os.path.join(ROOT, "data", "poses",
                             f"{receptor}_{source}_{ligand}{suffix}.pdbqt")
    pose_lines = _pose_model(pose_path, int(row["mode_used"]))
    pose_xyz = [_xyz(l) for l in pose_lines]

    near = set()
    for line in rec_lines:
        a = _xyz(line)
        if any((a[0] - c[0]) ** 2 + (a[1] - c[1]) ** 2 + (a[2] - c[2]) ** 2 < 110
               for c in pose_xyz):
            near.add(int(line[22:26]))

    phe_ring = _mean([_xyz(l) for l in rec_lines
                      if int(l[22:26]) == keys["phe"] and l[12:16].strip() in RING_NAMES])
    asn_side = _mean([_xyz(l) for l in rec_lines
                      if int(l[22:26]) == keys["asn"] and l[12:16].strip() in ("OD1", "ND2", "CG")])
    site = tuple((phe_ring[i] + asn_side[i]) / 2 for i in range(3))
    com = _mean([_xyz(l) for l in rec_lines])
    v = [site[i] - com[i] for i in range(3)]
    norm = math.sqrt(sum(c * c for c in v)) or 1.0
    outward = [c / norm for c in v]

    # the ligand's fused-ring centroid: heavy atoms with 2 or more heavy
    # neighbours, which excludes the methyls and the carbonyl oxygens
    def neighbours(p):
        return sum(1 for q in pose_xyz if q is not p and
                   (p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2 < 1.75 ** 2)
    lig_ring = _mean([p for p in pose_xyz if neighbours(p) >= 2])

    names = [l[12:16].strip() for l in pose_lines]
    hbonds = []
    # an empty hbond_pairs cell comes back from pandas as NaN, which is a float
    # and is truthy, so test the type rather than the truthiness
    pairs_text = row.get("hbond_pairs")
    if not isinstance(pairs_text, str):
        pairs_text = ""
    for part in pairs_text.split(";"):
        part = part.strip()
        if not part:
            continue
        pair, dist = part.rsplit(" ", 1)
        rec_name, lig_name = pair.split("-")
        a = next((_xyz(l) for l in rec_lines
                  if int(l[22:26]) == keys["asn"] and l[12:16].strip() == rec_name), None)
        b = next((pose_xyz[i] for i, nm in enumerate(names) if nm == lig_name), None)
        if a and b:
            hbonds.append({"a": list(a), "b": list(b), "d": dist})

    return {
        "receptor_pdb": "\n".join(rec_lines) + "\nEND",
        "pose_pdb": "\n".join(pose_lines) + "\nEND",
        "pocket_resi": sorted(near),
        "keys": keys,
        "outward": outward,
        "colour": RECEPTOR_COLORS[receptor],
        "lig_ring": list(lig_ring),
        "phe_ring": list(phe_ring),
        "hbonds": hbonds,
        "dark": dark,
        "height": height,
    }


def pocket_view(scene, met, warning=None):
    """`met` carries the three criterion booleans, so a contact is drawn only
    where it was actually measured to be there."""
    t = _theme(scene["dark"])
    payload = dict(scene)
    payload.pop("dark"); payload.pop("height")
    payload["met"] = met
    body = f"""
<div class="bar">
  <button class="go" id="play">&#9654; Play approach</button>
  <button id="spin" aria-pressed="false">Orbit</button>
  <button id="surf" aria-pressed="true">Pocket surface</button>
</div>
<div id="box"><div id="gl" style="position:absolute;inset:0"></div><div class="phase" id="phase"></div>{
  '<div class="warn">' + warning + '</div>' if warning else ''}</div>
<div class="legend">
  <span><i class="sw" style="background:{scene['colour']}"></i>Receptor</span>
  <span><i class="sw" style="background:#c8a25a"></i>Ligand</span>
  <span><i class="sw" style="background:#e8b23a"></i>Measured hydrogen bond</span>
  <span><i class="sw" style="background:#9b6fd4"></i>Measured &#960;-stack</span>
</div>
{_LOADER}
<script>
const S = {json.dumps(payload)};
let v = null, lig = null, atoms = null, timer = null, spinning = false, surfOn = true;
const LIGSTYLE = {{stick:{{radius:0.21,colorscheme:"yellowCarbon"}},
                  sphere:{{scale:0.26,colorscheme:"yellowCarbon"}}}};
const phase = t => document.getElementById("phase").textContent = t;

function parse(txt){{
  return txt.split("\\n").filter(l => l.startsWith("HETATM")).map(l => ({{
    head: l.slice(0,30), tail: l.slice(54),
    x: parseFloat(l.slice(30,38)), y: parseFloat(l.slice(38,46)), z: parseFloat(l.slice(46,54))}}));
}}
function shifted(off){{
  const n = x => x.toFixed(3).padStart(8);
  return atoms.map(a => a.head + n(a.x + S.outward[0]*off) + n(a.y + S.outward[1]*off)
                              + n(a.z + S.outward[2]*off) + a.tail).join("\\n") + "\\nEND";
}}
function setLigand(off){{
  if(lig) v.removeModel(lig);
  lig = v.addModel(shifted(off), "pdb");
  lig.setStyle({{}}, LIGSTYLE);
  v.render();
}}
function build(){{
  v.clear(); v.removeAllSurfaces(); v.removeAllLabels(); v.removeAllShapes();
  lig = null;
  const rec = v.addModel(S.receptor_pdb, "pdb");
  rec.setStyle({{}}, {{cartoon:{{color:S.colour, opacity:0.95, thickness:0.32, arrows:true}}}});
  // GLModel has no addStyle: the third argument of setStyle is what adds a
  // style on top of the one already set, rather than replacing it.
  rec.setStyle({{resi:[S.keys.asn, S.keys.phe, S.keys.leu]}},
               {{stick:{{radius:0.19, colorscheme:"whiteCarbon"}}}}, true);
  setLigand(0);
  v.zoomTo({{model:lig}}); v.zoom(0.42); v.render();   // structure on screen from here
  phase("docked pose");
  try {{
    [["ASN",S.keys.asn],["PHE",S.keys.phe],["LEU",S.keys.leu]].forEach(([nm,ri]) =>
      v.addLabel(nm+ri, {{fontSize:11, backgroundColor:S.colour, backgroundOpacity:0.9,
        fontColor:"white", borderThickness:0, inFront:true}}, {{resi:ri, atom:"CA"}}));
    v.render();
  }} catch(e) {{}}
  // the surface comes last on purpose: if it will not compute, the structure stays visible
  if(surfOn){{
    try {{
      const pr = v.addSurface($3Dmol.SurfaceType.MS, {{opacity:0.6, color:S.colour}},
                              {{resi:S.pocket_resi}}, {{resi:S.pocket_resi}});
      if(pr && pr.then) pr.then(() => v.render(), () => {{}});
      else v.render();
    }} catch(e) {{}}
  }}
  if(spinning) v.spin("y", 0.35);
}}
function contacts(){{
  const p = a => ({{x:a[0], y:a[1], z:a[2]}});
  const mid = (a,b) => ({{x:(a[0]+b[0])/2, y:(a[1]+b[1])/2, z:(a[2]+b[2])/2}});
  if(S.met.hbond) S.hbonds.forEach(h => {{
    v.addCylinder({{start:p(h.a), end:p(h.b), radius:0.07, dashed:true,
                   fromCap:1, toCap:1, color:"#e8b23a"}});
    v.addLabel(h.d + " \\u00c5", {{fontSize:10, backgroundColor:"#e8b23a", backgroundOpacity:0.9,
      fontColor:"#1b1402", borderThickness:0, inFront:true, position: mid(h.a, h.b)}});
  }});
  if(S.met.pistack){{
    v.addCylinder({{start:p(S.lig_ring), end:p(S.phe_ring), radius:0.07, dashed:true,
                   fromCap:1, toCap:1, color:"#9b6fd4"}});
    v.addLabel("\\u03c0 " + S.met.pistack_dist + " \\u00c5", {{fontSize:10, backgroundColor:"#9b6fd4",
      backgroundOpacity:0.9, fontColor:"white", borderThickness:0, inFront:true,
      position: mid(S.lig_ring, S.phe_ring)}});
  }}
  v.render();
}}
function play(){{
  if(timer) clearInterval(timer);
  build();
  const START = 26, N = 58;
  let i = 0;
  v.zoomTo({{model:lig}}); v.zoom(0.30); v.render();
  timer = setInterval(() => {{
    i++;
    if(i > N){{
      clearInterval(timer); timer = null;
      phase(S.met.in_site ? "docked \\u2014 measured contacts" : "settled outside the site");
      contacts();
      v.zoomTo({{model:lig}}); v.zoom(0.45); v.render();
      return;
    }}
    const e = 1 - Math.pow(1 - i/N, 3);
    setLigand(START * (1 - e));
    phase(i/N < 0.9 ? "approaching \\u00b7 " + (START*(1-e)).toFixed(1) + " \\u00c5 out"
                    : "settling into the pose");
  }}, 55);
}}
load3Dmol(ok => {{
  const box = document.getElementById("box");
  if(!ok){{ fail(box, "The 3D library did not load.",
    "3Dmol.js is fetched from a CDN (cdnjs, then jsdelivr, then unpkg). All were unreachable "
    + "\u2014 usually a network or firewall block. Drop a copy at lib/3Dmol-min.js to work offline."); return; }}
  if(!webglOK()){{ fail(box, "This browser has 3D graphics (WebGL) switched off.",
    "The app itself is fine. Turn hardware acceleration on in the browser settings, "
    + "or open it in another browser."); return; }}
  try {{
    v = $3Dmol.createViewer(document.getElementById("gl"), {{backgroundColor:"{t['bg']}"}});
    if(!v) throw new Error("createViewer returned nothing");
    atoms = parse(S.pose_pdb);
    build();
    contacts();
  }} catch(e) {{
    fail(box, "The 3D view could not be built.", String(e && e.message || e));
    return;
  }}
  document.getElementById("play").onclick = play;
  document.getElementById("spin").onclick = e => {{
    spinning = !spinning;
    e.currentTarget.setAttribute("aria-pressed", String(spinning));
    v.spin(spinning ? "y" : false, 0.35);
  }};
  document.getElementById("surf").onclick = e => {{
    surfOn = !surfOn;
    e.currentTarget.setAttribute("aria-pressed", String(surfOn));
    build(); contacts();
  }};
}});
</script>"""
    return _SHELL % dict(t, h=scene["height"], body=body)
