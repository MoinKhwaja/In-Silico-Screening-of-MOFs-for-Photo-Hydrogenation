#!/usr/bin/env python3
"""Compare closed-shell (RKS) vs spin-polarized FM (UKS, MULT 13) energies
for the qmof-ea9f3ea (Ni-MOF-74) s0->s5 reaction profile."""
import csv
from pathlib import Path

HA_TO_EV = 27.211386245988

ROOT = Path(__file__).resolve().parents[1]
RKS_OUT = Path("/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft/DFT/complete_dft_input/ea9f3ea")
UKS_OUT = ROOT / "inputs" / "ea9f3ea"


def final_energy(out_path: Path) -> float:
    """Return the last 'ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: <value>' from a CP2K log."""
    last = None
    for line in out_path.read_text().splitlines():
        if line.startswith(" ENERGY|"):
            last = line
    if last is None:
        raise RuntimeError(f"no ENERGY line found in {out_path}")
    return float(last.rsplit(":", 1)[1])


def main():
    stages = ["s0", "s1", "s2", "s3", "s4", "s5"]
    rks = {s: final_energy(RKS_OUT / f"{s}.out") for s in stages}
    uks = {s: final_energy(UKS_OUT / f"{s}.out") for s in stages}

    rows = []
    for s in stages:
        delta_pol = (uks[s] - rks[s]) * HA_TO_EV
        rows.append({
            "stage": s,
            "E_RKS_Ha": rks[s],
            "E_UKS_Ha": uks[s],
            "dE_pol_eV": delta_pol,
        })

    transitions = [("s0", "s1"), ("s1", "s2"), ("s2", "s3"), ("s3", "s4"), ("s4", "s5")]
    trans_rows = []
    for a, b in transitions:
        d_rks = (rks[b] - rks[a]) * HA_TO_EV
        d_uks = (uks[b] - uks[a]) * HA_TO_EV
        shift = d_uks - d_rks
        trans_rows.append({
            "transition": f"{a}->{b}",
            "dE_step_RKS_eV": d_rks,
            "dE_step_UKS_eV": d_uks,
            "shift_eV": shift,
        })

    print("=" * 78)
    print("Absolute energies and per-stage polarization stabilization")
    print("=" * 78)
    print(f"{'stage':<6} {'E_RKS [Ha]':>18} {'E_UKS [Ha]':>18} {'E_UKS-E_RKS [eV]':>20}")
    for r in rows:
        print(f"{r['stage']:<6} {r['E_RKS_Ha']:>18.6f} {r['E_UKS_Ha']:>18.6f} {r['dE_pol_eV']:>20.4f}")

    print()
    print("=" * 78)
    print("Per-transition reaction energies (UKS vs RKS) and the shift")
    print("=" * 78)
    print(f"{'transition':<10} {'dE_RKS [eV]':>14} {'dE_UKS [eV]':>14} {'shift [eV]':>14} {'shift [meV]':>14}")
    for r in trans_rows:
        print(
            f"{r['transition']:<10} {r['dE_step_RKS_eV']:>14.4f} "
            f"{r['dE_step_UKS_eV']:>14.4f} {r['shift_eV']:>14.4f} {r['shift_eV']*1000:>14.1f}"
        )

    out_csv = ROOT / "analysis" / "uks_vs_rks_summary.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stage", "E_RKS_Ha", "E_UKS_Ha", "dE_pol_eV"])
        for r in rows:
            w.writerow([r["stage"], r["E_RKS_Ha"], r["E_UKS_Ha"], r["dE_pol_eV"]])
        w.writerow([])
        w.writerow(["transition", "dE_step_RKS_eV", "dE_step_UKS_eV", "shift_eV"])
        for r in trans_rows:
            w.writerow([r["transition"], r["dE_step_RKS_eV"], r["dE_step_UKS_eV"], r["shift_eV"]])
    print(f"\nWrote {out_csv}")


if __name__ == "__main__":
    main()
