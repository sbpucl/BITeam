#!/usr/bin/env python3
"""PNG images of the STRUCTURES comparisons, side-on with the transmembrane helices vertical. White background
(red = first group only, blue = second only, gold = both); --black renders the PyMOL sessions instead.
Usage: source config.sh && python 04_render_structures.py [--black]"""
import os
import sys

from pymol import cmd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "helpers"))
import common as C

COL = {"1.0": [0.75, 0.16, 0.16], "-1.0": [0.18, 0.37, 0.66], "0.5": [0.90, 0.65, 0.00]}
black = "--black" in sys.argv[1:]


def view(bg):
    cmd.orient()
    cmd.turn("x", -90)
    cmd.turn("y", 180)
    cmd.bg_color(bg)
    cmd.set("ray_opaque_background", 1)


for name in os.environ.get("STRUCTURES", "").split():
    base = os.path.join(C.OUT, f"{name}_{C.POP}")
    cmd.reinitialize()
    if black:
        cmd.load(base + ".pse")
        view("black")
        out = base + ".png"
    else:
        cmd.load(os.path.join(C.OUT, f"{C.PDB_ID}.pdb"), "s")
        cmd.hide("everything")
        cmd.show("cartoon")
        cmd.set_color("cartoon_grey", [0.80, 0.80, 0.80])
        cmd.color("cartoon_grey")
        for k, rgb in COL.items():
            cmd.set_color("lab" + k.replace(".", "_").replace("-", "m"), rgb)
        for line in open(os.path.join(C.OUT, f"{C.PDB_ID}_{name}_labels.tsv")):
            chain, res, lab = line.split()
            sel = f"chain {chain} and resi {res} and name CA"
            cmd.color("lab" + str(float(lab)).replace(".", "_").replace("-", "m"), sel)
            cmd.show("spheres", sel)
        cmd.set("sphere_scale", 1.0)
        view("white")
        cmd.set("ray_trace_mode", 0)
        cmd.set("antialias", 2)
        out = base + "_white.png"
    cmd.png(out, width=1680, height=1218, dpi=300, ray=1)
    print("wrote", out)
