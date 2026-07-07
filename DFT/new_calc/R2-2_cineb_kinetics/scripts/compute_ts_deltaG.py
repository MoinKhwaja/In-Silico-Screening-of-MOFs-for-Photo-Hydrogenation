"""
Preliminary DeltaG-double-dagger for the six RDS saddles.

  dG_ts(T) = E_a(elec, CI-NEB) + G_corr(TS) - G_corr(A_proxy)

  G_corr(TS): from tsfreq/ts_freq.out PHVA modes; the dominant (most
      negative) imaginary mode is REMOVED (it is the reaction coordinate);
      residual imaginaries are inverted to |nu| (they are real curvature on
      the same reacting H atoms at CI-NEB convergence — see localization
      analysis). Sensitivity of invert-vs-drop is reported.

  G_corr(A_proxy): the band reactant is s_n + docked H2 (atom counts verified:
      every band n_total = R2-3 s_n n_total + 2). Proxy = R2-3 s_n PHVA modes
      (small imaginaries inverted, same treatment) + docked-H2 6-mode proxy
      (actual H2 stretch from R2-3 molecules/h2_freq.out + 5 librational modes
      at the 100 cm^-1 qRRHO floor). Exact replacement comes from the
      reactfreq/ jobs (8057803-08) when they land.

Vibrational partition functions / qRRHO from R2-3 analysis/quasi_rrho.py.
"""
import sys
from pathlib import Path

R23 = Path("/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft/Review_one/new_calc/R2-3_zpe_entropy")
R22 = Path("/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft/Review_one/new_calc/R2-2_cineb_kinetics")
sys.path.insert(0, str(R23 / "analysis"))
from quasi_rrho import (parse_frequencies_cm1, harmonic_zpe_eV,
                        harmonic_U_vib_eV, grimme_qrrho_S_vib)

EV_PER_J = 1.0 / 1.602176634e-19
TEMPS = (298.15, 623.15)
FLOOR = 100.0   # cm^-1, docked-H2 libration proxy = qRRHO cutoff

# (material, band, R2-3 reactant state, E_a fwd eV from cineb-1.ener)
CASES = [
    ("0e64acd", "s4_to_s5_band",  "s4", 3.89),
    ("07c07d3", "s4_to_s5_band2", "s4", 3.84),
    ("74ace65", "s4_to_s5_band",  "s4", 4.74),
    ("91692c9", "s4_to_s5_band",  "s4", 4.75),
    ("52ef7e9", "s3_to_s4_min",   "s3", 2.97),
    ("52ef7e9", "s4_to_s5_bandA", "s4", 3.35),
]


def g_corr(freqs, T):
    """ZPE + U_vib - T*S_vib(qRRHO), eV, over positive modes."""
    zpe = harmonic_zpe_eV(freqs)
    u = harmonic_U_vib_eV(freqs, T)
    ts = T * grimme_qrrho_S_vib(freqs, T) * EV_PER_J
    return zpe + u - ts, zpe


def ts_modes(out_path):
    """(real modes incl. inverted residual imag, nu_dagger, residual_imags, dropped-variant)"""
    f = parse_frequencies_cm1(out_path)
    imag = sorted([v for v in f if v < 0])
    real = [v for v in f if v >= 0]
    nu_dag = imag[0]
    residual = imag[1:]
    inverted = real + [abs(v) for v in residual]
    dropped = real[:]
    return inverted, dropped, nu_dag, residual


def min_modes(out_path):
    """Minimum: invert any (small) imaginaries."""
    f = parse_frequencies_cm1(out_path)
    return [abs(v) for v in f]


# H2 gas stretch from the R2-3 gas reference
h2_freqs = [v for v in parse_frequencies_cm1(R23 / "runs/molecules/h2_freq.out") if v > 500]
H2_STRETCH = max(h2_freqs)
DOCKED_H2 = [H2_STRETCH] + [FLOOR] * 5
print(f"H2 stretch from R2-3 gas ref: {H2_STRETCH:.1f} cm^-1; "
      f"docked-H2 proxy = [{H2_STRETCH:.0f}, 5x{FLOOR:.0f}] cm^-1\n")

hdr = (f"{'material':9s} {'band':15s} {'nu_dag':>8s} {'E_a':>6s} "
       + "".join(f" {'dZPE':>6s} {'dG'+str(int(T))+'K':>8s}" for T in TEMPS)
       + f" {'sens':>5s}  ref")
print(hdr)
rows = []
for mat, band, sn, ea in CASES:
    inv, drop, nu_dag, resid = ts_modes(R22 / "runs" / mat / band / "tsfreq/ts_freq.out")
    # Prefer the EXACT reactant: reactfreq/ PHVA on band replica 1 with the
    # identical active-atom list (jobs 8057803-08). Fall back to the
    # s_n + docked-H2 proxy, which is only valid when mode counts match.
    react_out = R22 / "runs" / mat / band / "reactfreq/react_freq.out"
    exact = react_out.exists() and "PROGRAM ENDED" in react_out.read_text()[-3000:]
    if exact:
        react = min_modes(react_out)
        h2_modes = []          # H2 already inside the reactant active set
        ref = "exact"
    else:
        react = min_modes(R23 / "runs" / mat / f"{sn}_freq.out")
        h2_modes = DOCKED_H2
        ref = "proxy"
        if len(inv) + 1 != len(react) + len(h2_modes):
            ref = "PROXY-MISMATCH(unreliable)"
    out = f"{mat:9s} {band:15s} {nu_dag:8.1f} {ea:6.2f}"
    row = dict(mat=mat, band=band, nu=nu_dag, ea=ea, n_resid=len(resid), ref=ref)
    for T in TEMPS:
        g_ts, zpe_ts = g_corr(inv, T)
        g_sn, zpe_sn = g_corr(react, T)
        g_h2, zpe_h2 = g_corr(h2_modes, T) if h2_modes else (0.0, 0.0)
        dg = ea + g_ts - g_sn - g_h2
        dzpe = zpe_ts - zpe_sn - zpe_h2
        out += f" {dzpe:6.2f} {dg:8.2f}"
        row[f"dG_{int(T)}"] = round(dg, 3)
        row[f"dZPE_{int(T)}"] = round(dzpe, 3)
        if T == TEMPS[0]:
            g_ts_d, _ = g_corr(drop, T)
            row["sens_drop_vs_invert"] = round((g_ts_d) - (g_ts), 3)
    out += f" {row['sens_drop_vs_invert']:5.2f}  {ref}"
    print(out)
    rows.append(row)

import json
(R22 / "analysis").mkdir(exist_ok=True)
(R22 / "analysis/ts_deltaG_preliminary.json").write_text(json.dumps(rows, indent=1))
print(f"\nWrote {R22/'analysis/ts_deltaG_preliminary.json'}")
print("dZPE / dG include the docked-H2 proxy; 'sens' = G_corr(TS) change if residual")
print("imaginaries are dropped instead of inverted (uncertainty from that choice, eV).")
