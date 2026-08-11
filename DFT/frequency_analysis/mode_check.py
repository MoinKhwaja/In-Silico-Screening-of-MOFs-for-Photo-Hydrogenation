#!/usr/bin/env python3
"""C6 check: characterize every imaginary mode of the 6 TS PHVA Hessians.
For each imaginary mode: top contributing atoms, fraction of amplitude on the
dominant (reaction-coordinate) mode's atoms, and centroid distance from the
reaction center. Pure stdlib."""
import math, re, os

BASE = "/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft/Review_one/new_calc/R2-2_cineb_kinetics/runs"
SADDLES = [
    ("52ef7e9  s3->s4 (refined)", "52ef7e9/s3_to_s4_min/tsfreq"),
    ("52ef7e9  s4->s5", "52ef7e9/s4_to_s5_bandA/tsfreq"),
    ("91692c9  s4->s5", "91692c9/s4_to_s5_band/tsfreq"),
    ("74ace65  s4->s5", "74ace65/s4_to_s5_band/tsfreq"),
    ("0e64acd  s4->s5", "0e64acd/s4_to_s5_band/tsfreq"),
    ("07c07d3  s4->s5", "07c07d3/s4_to_s5_band2/tsfreq"),
]
BOHR = 0.529177

def parse_molden(path):
    atoms, freqs, modes = [], [], []
    section = None
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('['):
                section = s.split(']')[0][1:].strip().lower()
                continue
            if not s:
                continue
            if section == 'atoms':
                p = s.split()
                atoms.append((p[0], float(p[3]) * BOHR, float(p[4]) * BOHR, float(p[5]) * BOHR))
            elif section == 'freq':
                freqs.append(float(s))
            elif section == 'fr-norm-coord':
                if s.lower().startswith('vibration'):
                    modes.append([])
                else:
                    modes[-1].extend(float(x) for x in s.split())
    return atoms, freqs, modes

def atom_norms(mode):
    return [math.sqrt(mode[3*i]**2 + mode[3*i+1]**2 + mode[3*i+2]**2)
            for i in range(len(mode)//3)]

def centroid(atoms, norms):
    tot = sum(n*n for n in norms) or 1.0
    cx = sum(n*n*atoms[i][1] for i, n in enumerate(norms)) / tot
    cy = sum(n*n*atoms[i][2] for i, n in enumerate(norms)) / tot
    cz = sum(n*n*atoms[i][3] for i, n in enumerate(norms)) / tot
    return cx, cy, cz

for label, rel in SADDLES:
    mol = os.path.join(BASE, rel, "ts_freq-VIBRATIONS-1.mol")
    atoms, freqs, modes = parse_molden(mol)
    imag = [(f, m) for f, m in zip(freqs, modes) if f < 0]
    imag.sort(key=lambda t: t[0])  # most negative first
    dom_f, dom_m = imag[0]
    dom_norms = atom_norms(dom_m)
    tot_dom = sum(n*n for n in dom_norms)
    dom_rank = sorted(range(len(dom_norms)), key=lambda i: -dom_norms[i])
    dom_set = set(dom_rank[:5])
    dom_cen = centroid(atoms, dom_norms)
    print(f"\n=== {label}   ({len(atoms)} atoms, {len(imag)} imaginary) ===")
    for f, m in imag:
        norms = atom_norms(m)
        tot = sum(n*n for n in norms) or 1.0
        rank = sorted(range(len(norms)), key=lambda i: -norms[i])
        top = ", ".join(f"{atoms[i][0]}{i+1}({norms[i]**2/tot*100:.0f}%)" for i in rank[:4])
        on_dom = sum(norms[i]**2 for i in dom_set) / tot * 100
        cen = centroid(atoms, norms)
        dist = math.dist(cen, dom_cen)
        tag = "DOMINANT" if f == dom_f else ("SAME-SITE" if on_dom > 50 else ("boundary" if on_dom < 20 else "mixed"))
        print(f"  {f:9.1f} cm-1 | on-RC-atoms {on_dom:5.1f}% | d(centroid) {dist:5.2f} A | {top}   [{tag}]")
