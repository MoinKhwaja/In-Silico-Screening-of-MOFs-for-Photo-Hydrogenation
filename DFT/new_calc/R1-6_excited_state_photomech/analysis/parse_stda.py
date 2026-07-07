#!/usr/bin/env python3
"""
R1-6 Phase 2 / Option B post-processing (plan sec 6.2).
Parse the sTDA (TDDFPT) excitation table from each candidate's optB_stda/stda.out:
optical gap (S1), the first BRIGHT state (oscillator strength above threshold),
and the full state list. Cross-references the HSE06 fundamental gap from Option A
to report the exciton binding energy.

    python3 parse_stda.py [id ...]      ->  analysis/stda_results.csv

NTO character (LC / LMCT / MLCT / LLCT) is NOT auto-classified here: it needs the
node-vs-linker population of the dominant hole/particle NTOs. The &NTO_ANALYSIS
cubes are written per run for visual/Mulliken assignment; this script flags that.
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "runs")
BRIGHT = 0.05          # oscillator strength threshold for a "bright" state

STATE_RE = re.compile(
    r"TDDFPT\|\s+(\d+)\s+(-?\d+\.\d+)\s+\S+\s+\S+\s+\S+\s+(\d\.\d+E[+-]\d+)")


def fundamental_gap(cid):
    o = os.path.join(RUNS, cid, "optA_hybrid_singlepoint", "hse06_sp.out")
    if not os.path.exists(o):
        return None
    txt = open(o, errors="replace").read()
    fer = [float(x) for x in re.findall(r"Fermi Energy \[eV\]\s*:\s*(-?\d+\.\d+)", txt)]
    gap = [float(x) for x in re.findall(r"HOMO - LUMO gap \[eV\]\s*:\s*(-?\d+\.\d+)", txt)]
    if not fer or not gap:
        return None
    nsp = 2 if re.search(r"occupied subspace spin\s+2", txt) else 1
    fer, gap = fer[-nsp:], gap[-nsp:]
    return round(min(f + g for f, g in zip(fer, gap)) - max(fer), 3)


def parse_states(out):
    states = []
    for m in STATE_RE.finditer(open(out, errors="replace").read()):
        states.append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
    return states


def main():
    ids = sys.argv[1:] or sorted(
        d for d in os.listdir(RUNS)
        if os.path.exists(os.path.join(RUNS, d, "optB_stda", "stda.out")))
    rows = []
    for cid in ids:
        out = os.path.join(RUNS, cid, "optB_stda", "stda.out")
        if not os.path.exists(out) or "PROGRAM ENDED" not in open(out, errors="replace").read():
            print(f"  {cid}: sTDA not finished — skipping"); continue
        st = parse_states(out)
        if not st:
            print(f"  {cid}: no TDDFPT states parsed"); continue
        s1 = st[0][1]
        bright = next(((n, e, f) for n, e, f in st if f > BRIGHT), None)
        fgap = fundamental_gap(cid)
        row = {
            "candidate": cid,
            "n_states": len(st),
            "S1_optical_eV": round(s1, 3),
            "S1_osc": round(st[0][2], 4),
            "first_bright_state": bright[0] if bright else None,
            "first_bright_eV": round(bright[1], 3) if bright else None,
            "first_bright_osc": round(bright[2], 4) if bright else None,
            "fundamental_gap_eV": fgap,
            "exciton_binding_eV": round(fgap - s1, 3) if fgap else None,
        }
        rows.append(row)

    cols = ["candidate", "n_states", "S1_optical_eV", "S1_osc",
            "first_bright_state", "first_bright_eV", "first_bright_osc",
            "fundamental_gap_eV", "exciton_binding_eV"]
    out_csv = os.path.join(HERE, "stda_results.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"{'cand':9} {'S1(opt)':>8} {'f(S1)':>7} {'1st bright':>10} {'f':>7} "
          f"{'fund.gap':>9} {'E_bind':>7}")
    for r in rows:
        b = f"S{r['first_bright_state']}={r['first_bright_eV']}" if r['first_bright_state'] else "none<thr"
        print(f"{r['candidate']:9} {r['S1_optical_eV']:>8} {r['S1_osc']:>7} {b:>10} "
              f"{str(r['first_bright_osc']):>7} {str(r['fundamental_gap_eV']):>9} "
              f"{str(r['exciton_binding_eV']):>7}")
    print(f"\nWrote {out_csv}  (bright threshold f>{BRIGHT})")
    print("NTO character (LC/LMCT/MLCT/LLCT): assign from &NTO_ANALYSIS cubes per run.")


if __name__ == "__main__":
    main()
