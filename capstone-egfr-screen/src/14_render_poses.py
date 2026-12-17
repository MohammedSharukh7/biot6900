"""
One rendered figure per compound, each in the EGFR ATP pocket.

Writes figures/pose_<name>.png - ray-traced PNGs you can drop straight
into a report or deck.

Setup (Colab):
    !pip install pymol-open-source -q
    !pip install py3Dmol -q          # only if you also want interactive views

Then, from the project directory:
    exec(open("view_all_poses.py").read())
    superpose_all()                  # writes super_<name>.cif
    exec(open("render_pose_figures.py").read())
    render_all()

Each figure shows:
  - the EGFR kinase domain as a pale cartoon
  - the compound as coloured sticks
  - crystallographic erlotinib (PDB 1M17) as a thin dark wire for reference
  - the hinge, gatekeeper, catalytic lysine and DFG aspartate labelled
"""

import os

CRYSTAL = "1M17.pdb"
OUTDIR = "figures"

# key pocket residues, 1M17 numbering
KEY = {769: "Met769 hinge", 766: "Thr766 gatekeeper",
       721: "Lys721 cat.", 831: "Asp831 DFG"}

COMPOUNDS = [
    ("CHEMBL53428", "pIC50 10.04", "deeppurple"),
    ("CHEMBL188762", "pIC50 9.37", "orange"),
    ("erlotinib", "pIC50 7.64", "cyan"),
    ("vandetanib", "pIC50 7.61", "marine"),
    ("CHEMBL190651", "pIC50 5.00", "yellow"),
    ("maraviroc", "no measured value", "green"),
    ("CHEMBL263079", "decoy D1", "grey60"),
    ("CHEMBL6638", "decoy D2", "grey60"),
    ("CHEMBL6714", "decoy D3", "grey60"),
    ("CHEMBL7019", "decoy D4", "grey60"),
    ("CHEMBL6647", "decoy D5", "grey60"),
]


def render_one(name, colour="cyan", label="", width=1600, height=1200,
               show_crystal_ligand=True, show_labels=True):
    """Render a single compound in the pocket."""
    from pymol import cmd

    path = f"super_{name}.cif"
    if not os.path.exists(path):
        print(f"{name:<16} super_{name}.cif missing - run superpose_all()")
        return None

    os.makedirs(OUTDIR, exist_ok=True)
    cmd.reinitialize()
    cmd.bg_color("white")

    cmd.load(CRYSTAL, "xtal")
    cmd.load(path, "pred")

    cmd.hide("everything", "all")

    # receptor from the crystal, pale
    cmd.show("cartoon", "xtal and polymer")
    cmd.color("grey90", "xtal and polymer")
    cmd.set("cartoon_transparency", 0.55, "xtal")

    # the predicted ligand
    cmd.select("lig", "pred and resn LIG1")
    if cmd.count_atoms("lig") == 0:
        cmd.select("lig", "pred and not polymer and not solvent")
    cmd.show("sticks", "lig")
    cmd.color(colour, "lig")
    cmd.set("stick_radius", 0.20, "lig")
    cmd.util.cnc("lig")          # colour N/O/halogens by element

    # crystallographic erlotinib for reference
    if show_crystal_ligand:
        cmd.select("aq4", "xtal and resn AQ4")
        cmd.show("sticks", "aq4")
        cmd.color("grey30", "aq4")
        cmd.set("stick_radius", 0.07, "aq4")

    # key pocket residues
    if show_labels:
        sel = " or ".join(f"resi {r}" for r in KEY)
        cmd.select("keyres", f"xtal and polymer and ({sel})")
        cmd.show("sticks", "keyres and sidechain")
        cmd.color("grey50", "keyres and elem C")
        cmd.set("stick_radius", 0.10, "keyres")
        for resi, text in KEY.items():
            cmd.label(f"xtal and resi {resi} and name CA", f'"{text}"')
        cmd.set("label_size", 15)
        cmd.set("label_color", "grey20")
        cmd.set("label_outline_color", "white")

    cmd.orient("lig")
    cmd.zoom("lig", 5.0)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("depth_cue", 0)

    out = f"{OUTDIR}/pose_{name}.png"
    cmd.ray(width, height)
    cmd.png(out, dpi=300)
    print(f"{name:<16} {label:<22} -> {out}")
    return out


def render_all(names=None, **kw):
    """Render every compound that has a superposed file."""
    targets = COMPOUNDS if names is None else [
        c for c in COMPOUNDS if c[0] in names]
    written = []
    for name, label, colour in targets:
        p = render_one(name, colour=colour, label=label, **kw)
        if p:
            written.append(p)
    print(f"\n{len(written)} figures written to {OUTDIR}/")
    return written


def show(paths=None):
    """Display the rendered figures inline."""
    import glob
    from IPython.display import Image, display
    for p in sorted(paths or glob.glob(f"{OUTDIR}/pose_*.png")):
        print(p)
        display(Image(p, width=700))


if __name__ == "__main__":
    print(__doc__)
