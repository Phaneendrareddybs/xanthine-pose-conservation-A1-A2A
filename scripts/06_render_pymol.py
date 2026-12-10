"""
Step 6 - Publication-quality figures with PyMOL.

The Streamlit app draws poses with Plotly, which is interactive but shows the
backbone as a smoothed trace. PyMOL does proper cartoon rendering: helices as
real ribbons, ray-traced, at whatever resolution a slide or a video needs.
Nothing here changes a single coordinate - it reads the same docked output the
analysis measured and draws it.

Three figure types per pose:
  overview  - the whole receptor, cartoon, ligand in the pocket
  pocket    - close-up on the binding site with the three key residues and
              the measured hydrogen bonds drawn as dashes
  turntable - a frame sequence that ffmpeg turns into a rotating clip

Receptor colours match the app: A1 blue, A2A green, ligand carbons yellow.

    pip install pymol-open-source
    python scripts/06_render_pymol.py --pose A2A_xray_caffeine_focused
    python scripts/06_render_pymol.py --all
    python scripts/06_render_pymol.py --pose A2A_xray_caffeine_focused --movie
"""
import os
import sys
import json
import glob
import argparse
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
POSES = os.path.join(ROOT, "data", "poses")
REC = os.path.join(ROOT, "data", "receptors")
RESULTS = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures")

# Same palette as app/pose3d.py. Kept in sync by hand; if you change one,
# change the other.
RECEPTOR_COLOR = {"A1": "0x4A9BE8", "A2A": "0x2FBE92"}
RECEPTOR_DEEP = {"A1": "0x1E5FA8", "A2A": "0x13805F"}
LIGAND_CARBON = "0xF5C542"
KEY_RESIDUES = {"A1": [254, 171, 250], "A2A": [253, 168, 249]}
# Each key residue gets its own hue so it separates from the receptor cartoon
# and from the other two. Same assignment as the app's interactive close-up:
# Asn 6.55 green, Phe 45.52 purple, the leucine teal.
RESIDUE_COLOR = {"asn": ("0x7FE3C4", "0x147A58"),
                 "phe": ("0xC9A6F0", "0x6A1B9A"),
                 "leu": ("0x79D7E8", "0x00707F")}
RESIDUE_ROLE = {"A1": {254: "asn", 171: "phe", 250: "leu"},
                "A2A": {253: "asn", 168: "phe", 249: "leu"}}
LABELS = {"A1": {254: "Asn254 6.55", 171: "Phe171 45.52", 250: "Leu250"},
          "A2A": {253: "Asn253 6.55", 168: "Phe168 45.52", 249: "Leu249"}}


def stem_for(pose_name, rmap):
    base = pose_name.replace("_focused", "")
    for stem, spec in rmap.items():
        if base.startswith(f"{spec['receptor']}_{spec['source']}_"):
            return stem, spec["receptor"]
    return None, None


def setup(cmd, pose_path, rec_pdb, receptor, bg="white"):
    cmd.reinitialize()
    cmd.load(rec_pdb, "rec")
    cmd.load(pose_path, "lig")
    # A docked PDBQT holds every mode as a state; state 1 is the pose the
    # analysis measured, so drop the rest rather than drawing nine ligands.
    if cmd.count_states("lig") > 1:
        cmd.create("pose", "lig", 1, 1)
        cmd.delete("lig")
        cmd.set_name("pose", "lig")

    dark = bg == "black"
    cmd.hide("everything")
    cmd.show("cartoon", "rec")
    # On white the mid-tone receptor colour washes out, so the deeper shade
    # of the same hue is used there. On black the mid tone is the readable one.
    cartoon_col = (RECEPTOR_COLOR if dark else RECEPTOR_DEEP).get(
        receptor, "0x8A96A8" if dark else "0x5A6676")
    cmd.color(cartoon_col, "rec")
    cmd.show("sticks", "lig")
    cmd.color(LIGAND_CARBON if dark else "0xD98E00", "lig and elem C")
    cmd.color("0x4D8DF0", "lig and elem N")
    cmd.color("0xE8503A", "lig and elem O")

    roles = RESIDUE_ROLE.get(receptor, {})
    for num in KEY_RESIDUES.get(receptor, []):
        sel = f"rec and resi {num} and not (name C+N+O)"
        cmd.show("sticks", sel)
        pair = RESIDUE_COLOR.get(roles.get(num), ("0xB0B8C4", "0x5A6676"))
        cmd.color(pair[0] if dark else pair[1], f"{sel} and elem C")

    cmd.bg_color("black" if dark else "white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("cartoon_transparency", 0.0)
    cmd.set("stick_radius", 0.17)
    cmd.set("ambient", 0.22 if dark else 0.42)
    cmd.set("specular", 0.35 if dark else 0.18)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    # On white, depth fog would wash the far helices into the page; on black
    # it adds depth. So it is on only for the dark look.
    cmd.set("depth_cue", 1 if dark else 0)
    cmd.set("fog_start", 0.45)
    cmd.set("label_color", "0xCBD6E6" if dark else "0x12192B")
    cmd.set("label_outline_color", "0x000000" if dark else "0xFFFFFF")
    cmd.set("label_size", 18)
    cmd.set("label_bg_color", "0x000000" if dark else "0xFFFFFF")
    cmd.set("label_bg_transparency", 0.25)
    cmd.set("dash_color", "0x7FB2FF" if dark else "0x1565C0")


def hbond_dashes(cmd, receptor, dark=True):
    """Draw the heavy-atom contacts under 3.5 Å to Asn 6.55, as measured."""
    asn = KEY_RESIDUES.get(receptor, [None])[0]
    if asn is None:
        return 0
    n = cmd.distance("hbonds",
                     f"rec and resi {asn} and name ND2+OD1",
                     "lig and (elem N or elem O)", 3.5, mode=0)
    cmd.set("dash_color", "0x7FB2FF" if dark else "0x1565C0", "hbonds")
    cmd.set("dash_width", 2.6, "hbonds")
    cmd.set("dash_gap", 0.35, "hbonds")
    cmd.set("label_size", 17)
    # The distance value sits right on top of the nearby residue label, and
    # the measured number is reported beside the figure anyway, so the dash
    # carries the contact and the text is left off.
    cmd.hide("labels", "hbonds")
    return n


def render(cmd, path, w, h):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cmd.png(path, width=w, height=h, dpi=200, ray=1)
    return path


def do_pose(cmd, pose_name, rmap, movie=False, width=1600, height=1100,
            bg="white"):
    pose_path = os.path.join(POSES, pose_name + ".pdbqt")
    if not os.path.exists(pose_path):
        print(f"  no such pose file: {pose_name}")
        return []
    stem, receptor = stem_for(pose_name, rmap)
    if stem is None:
        print(f"  cannot resolve receptor for {pose_name}")
        return []
    rec_pdb = os.path.join(REC, f"{stem}_clean.pdb")

    made = []
    setup(cmd, pose_path, rec_pdb, receptor, bg=bg)

    cmd.orient("rec")
    cmd.zoom("rec", 3)
    made.append(render(cmd, os.path.join(OUT, f"{pose_name}_overview.png"),
                       width, height))

    nb = hbond_dashes(cmd, receptor, dark=(bg == "black"))
    roles = RESIDUE_ROLE.get(receptor, {})
    for num in KEY_RESIDUES.get(receptor, []):
        lab = LABELS.get(receptor, {}).get(num, str(num))
        # Label the side-chain tip rather than the CA: the CA sits inside the
        # helix, so its label lands on the ribbon instead of the residue.
        sel = f"rec and resi {num} and name CZ+CD2+ND2+CB"
        if cmd.count_atoms(sel) == 0:
            sel = f"rec and resi {num} and name CA"
        cmd.label(f"first ({sel})", f'"{lab}"')
        pair = RESIDUE_COLOR.get(roles.get(num), ("0xCBD6E6", "0x12192B"))
        cmd.set("label_color", pair[0] if bg == "black" else pair[1],
                f"rec and resi {num}")
    cmd.orient("lig")
    cmd.zoom("lig", 7)
    # Enough to see the sticks through it, not so much that the helices
    # vanish into a white page.
    cmd.set("cartoon_transparency", 0.72 if bg == "black" else 0.45)
    made.append(render(cmd, os.path.join(OUT, f"{pose_name}_pocket.png"),
                       width, height))
    print(f"  {pose_name}: overview + pocket ({nb} H-bond dash(es))")

    if movie:
        frames = os.path.join(OUT, "frames", pose_name)
        os.makedirs(frames, exist_ok=True)
        cmd.set("cartoon_transparency", 0.0)
        cmd.orient("rec")
        cmd.zoom("rec", 3)
        n = 120
        for i in range(n):
            cmd.turn("y", 360.0 / n)
            render(cmd, os.path.join(frames, f"f{i:04d}.png"), 1280, 720)
        mp4 = os.path.join(OUT, f"{pose_name}_turntable.mp4")
        try:
            subprocess.run(
                ["ffmpeg", "-y", "-v", "error", "-framerate", "30",
                 "-i", os.path.join(frames, "f%04d.png"),
                 "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", mp4],
                check=True)
            made.append(mp4)
            print(f"  {pose_name}: turntable -> {os.path.relpath(mp4, ROOT)}")
        except (subprocess.CalledProcessError, FileNotFoundError):
            print(f"  {pose_name}: frames written to {frames}; ffmpeg not "
                  f"available to assemble them")
    return made


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pose", help="pose name without .pdbqt")
    ap.add_argument("--all", action="store_true", help="every production pose")
    ap.add_argument("--protocol", default="focused",
                    choices=["focused", "primary"])
    ap.add_argument("--movie", action="store_true",
                    help="also render a 360 degree turntable clip")
    ap.add_argument("--width", type=int, default=1600)
    ap.add_argument("--height", type=int, default=1100)
    ap.add_argument("--bg", default="white", choices=["white", "black"],
                    help="figure background; white for a light report or "
                         "dashboard, black for slides or video")
    args = ap.parse_args()

    try:
        import pymol
    except ImportError:
        sys.exit("PyMOL is not installed. Run:  pip install pymol-open-source")
    pymol.finish_launching(["pymol", "-qc"])
    from pymol import cmd

    rmap = json.load(open(os.path.join(RESULTS, "receptor_map.json")))
    os.makedirs(OUT, exist_ok=True)

    if args.all:
        sfx = "_focused" if args.protocol == "focused" else ""
        names = []
        for p in sorted(glob.glob(os.path.join(POSES, "*.pdbqt"))):
            b = os.path.basename(p)[:-6]
            if b.startswith("control_"):
                continue
            if args.protocol == "focused" and not b.endswith("_focused"):
                continue
            if args.protocol == "primary" and b.endswith("_focused"):
                continue
            names.append(b)
    elif args.pose:
        names = [args.pose]
    else:
        sys.exit("Give --pose <name> or --all")

    print(f"rendering {len(names)} pose(s) to {os.path.relpath(OUT, ROOT)}/")
    made = []
    for n in names:
        made += do_pose(cmd, n, rmap, movie=args.movie,
                        width=args.width, height=args.height, bg=args.bg)
    print(f"\n{len(made)} file(s) written")


if __name__ == "__main__":
    main()
