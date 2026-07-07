#!/usr/bin/env python3
"""
R1-6 sec 6.1 band-edge alignment figure.
Reads analysis/redox_alignment.csv (written by parse_redox_alignment.py) and
draws each candidate's HOMO->LUMO bar on the electrochemical (vs SHE) axis with
the CO2RR / HER / OER reference rungs overlaid.

    python3 plot_band_edges.py        ->  figures/band_edge_alignment.{png,pdf}
"""
import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "redox_alignment.csv")
FIGDIR = os.path.join(HERE, "figures")
os.makedirs(FIGDIR, exist_ok=True)

# Reference rungs vs SHE (V). H2-driven photo-hydrogenation: the hole is quenched
# by the supplied H2 (H+/H2 couple), NOT by water oxidation -> "capable" = LUMO
# above CH4/CO2 AND HOMO below H+/H2. (Water oxidation is not required and is omitted.)
RUNGS = [("CO$_2$/CO$_2^-$ (1e$^-$ activation)", -1.85, "#b30000"),
         ("H$^+$/H$_2$ (hole acceptor)", -0.41, "#6a51a3"),
         ("CH$_4$/CO$_2$ (target)", -0.24, "#238b45")]

LABELS = {  # short pretty labels
    "9f8e842": "Mg-MOF-74", "ea9f3ea": "Ni-MOF-74", "04c1119": "Zn-IRMOF-10",
    "52ef7e9": "Al-azo", "0e64acd": "Al(2)", "91692c9": "Al-F",
    "07c07d3": "Zn-nbo", "74ace65": "Zn-pyrazole",
}

rows = list(csv.DictReader(open(CSV)))
# order by LUMO (most reducing first)
rows.sort(key=lambda r: float(r["E_LUMO_vs_SHE_V"]))

fig, ax = plt.subplots(figsize=(11, 6))
xs = range(len(rows))
W = 0.62
for i, r in enumerate(rows):
    homo = float(r["E_HOMO_vs_SHE_V"]); lumo = float(r["E_LUMO_vs_SHE_V"])
    is_pc = r["photocatalyst"] == "True"
    soft = float(r["pore_plateau_std_eV"]) >= 0.05
    fc = "#74c476" if is_pc else "#bdbdbd"
    ax.add_patch(plt.Rectangle((i - W/2, lumo), W, homo - lumo,
                               facecolor=fc, edgecolor="black", lw=1.2,
                               hatch="//" if soft else None, alpha=0.95))
    ax.text(i, lumo - 0.10, f"{lumo:+.2f}", ha="center", va="top", fontsize=8)
    ax.text(i, homo + 0.10, f"{homo:+.2f}", ha="center", va="bottom", fontsize=8)
    ax.text(i, (homo + lumo)/2, f"{float(r['gap_eV']):.2f} eV",
            ha="center", va="center", fontsize=8, rotation=90)

for name, v, c in RUNGS:
    ax.axhline(v, color=c, ls="--", lw=1.3, zorder=0)
    ax.text(len(rows) - 0.4, v, f" {name} ({v:+.2f})", color=c,
            va="center", ha="left", fontsize=8.5)

ax.set_xticks(list(xs))
ax.set_xticklabels([f"{LABELS.get(r['candidate'], r['candidate'])}\n{r['candidate']}"
                    for r in rows], fontsize=8.5)
ax.set_ylabel("Potential vs SHE (V)")
ax.set_title("R1-6: HSE06 band edges for H$_2$-driven photo-CO$_2$ hydrogenation "
             "(in-pore vacuum reference)")
ax.invert_yaxis()                       # electrochemical convention: reducing up
ax.set_xlim(-0.6, len(rows) + 1.2)
ax.margins(y=0.08)
ax.grid(axis="y", ls=":", alpha=0.4)
legend = [Patch(facecolor="#74c476", edgecolor="black", label="reduces CO$_2$ + oxidizes H$_2$"),
          Patch(facecolor="#bdbdbd", edgecolor="black", label="not capable"),
          Patch(facecolor="white", edgecolor="black", hatch="//", label="soft ref (sub-6 Å pore, ±≥0.05 eV)")]
ax.legend(handles=legend, loc="lower left", fontsize=8, framealpha=0.9)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIGDIR, f"band_edge_alignment.{ext}"), dpi=200)
print("wrote", os.path.join(FIGDIR, "band_edge_alignment.png/.pdf"))
