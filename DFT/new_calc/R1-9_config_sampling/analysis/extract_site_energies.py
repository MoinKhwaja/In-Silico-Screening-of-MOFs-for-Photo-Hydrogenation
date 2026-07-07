"""
R1-9 -> R2-4 SI table: adsorption energies for CO2 orientation configs
(c_down / o_down / side_on) across the capture screen, plus the s2
protonation isomers.

Per config:
  E_final        last "ENERGY| Total FORCE_EVAL" of geoopt.out (Ha)
  dE_rel_eV      vs the lowest orientation of the same material
  E_bind_eV      E(config) - E(s0 bare) - E(CO2 gas)   [PBE-D3, same setup]
  OCO_deg        O-C-O angle of the CO2 (last 3 atoms of the final frame)
  dCM_A          shortest metal-to-CO2-carbon distance
  binding mode   chem if OCO < 150 deg else phys
  converged      GEOMETRY OPTIMIZATION COMPLETED present?

s2 isomers: dE vs the native s2 of DFT/complete_dft_input.
b028f18 excluded (invalid lanthanide physics, jobs killed - see
LANTHANIDE_EXCLUSIONS.md). ea9f3ea orientation configs are RKS
(screening-consistent); its UKS native-s1 reference is listed separately
and must not be mixed with RKS energies.

Outputs: analysis/site_orientation_table.{tsv,md,xlsx}
"""
import math
import re
from pathlib import Path

ROOT = Path("/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft")
RUNS = ROOT / "Review_one/new_calc/R1-9_config_sampling/runs"
SRC = ROOT / "DFT/complete_dft_input"
OUT = ROOT / "Review_one/new_calc/R1-9_config_sampling/analysis"
HA2EV = 27.211386245988
METALS = {"Ni","Mg","Zn","Cu","Co","Fe","Mn","Al","Ca","Cr","V","Ti","Cd","In","Nd","Tb"}
CONFIGS = ["s1_c_down", "s1_o_down", "s1_side_on"]
EXCLUDED = {"b028f18": "lanthanide (Nd+Cu) — invalid at closed-shell GGA, jobs killed"}

ENE_RE = re.compile(r"ENERGY\| Total FORCE_EVAL.*?(-\d+\.\d+)")

def last_energy(out: Path):
    e = None
    conv = False
    with out.open(errors="replace") as f:
        for line in f:
            m = ENE_RE.search(line)
            if m:
                e = float(m.group(1))
            elif "GEOMETRY OPTIMIZATION COMPLETED" in line:
                conv = True
    return e, conv

def last_frame(xyz: Path):
    lines = xyz.read_text().splitlines()
    heads = [i for i, l in enumerate(lines) if l.strip().isdigit()]
    n = int(lines[heads[-1]])
    atoms = []
    for l in lines[heads[-1] + 2 : heads[-1] + 2 + n]:
        p = l.split()
        atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    return atoms

def dist(a, b):
    return math.sqrt(sum((a[i+1]-b[i+1])**2 for i in range(3)))

def geom_descriptors(atoms):
    tail = atoms[-3:]
    cs = [a for a in tail if a[0] == "C"]
    os_ = [a for a in tail if a[0] == "O"]
    assert len(cs) == 1 and len(os_) == 2, f"unexpected CO2 tail: {[a[0] for a in tail]}"
    c, (o1, o2) = cs[0], os_
    v1 = [o1[i+1]-c[i+1] for i in range(3)]
    v2 = [o2[i+1]-c[i+1] for i in range(3)]
    cosang = sum(x*y for x, y in zip(v1, v2)) / (
        math.sqrt(sum(x*x for x in v1)) * math.sqrt(sum(y*y for y in v2)))
    oco = math.degrees(math.acos(max(-1, min(1, cosang))))
    metals = [a for a in atoms[:-3] if a[0] in METALS]
    dcm = min((dist(m, c) for m in metals), default=float("nan"))
    mel = min(metals, key=lambda m: dist(m, c))[0] if metals else "?"
    return oco, dcm, mel

R16_RUNS = ROOT / "Review_one/new_calc/R1-6_excited_state_photomech/runs"

def find_out(qid, name):
    """Locate a converged sN.out: complete_dft_input/<id>/, its input/ subdir,
    or (9f8e842 s0/s1) the R1-6 geoopt dirs where they were actually run."""
    step = name.split(".")[0]
    for cand in (SRC / qid / name,
                 SRC / qid / "input" / name,
                 R16_RUNS / qid / f"{step}_geoopt" / name):
        if cand.exists():
            return cand
    raise FileNotFoundError(f"{name} for {qid}")

e_co2, _ = last_energy(SRC / "molecules/co2.out")

rows, s2rows = [], []
for mat in sorted(p.name for p in RUNS.iterdir() if p.is_dir()):
    if mat in EXCLUDED:
        rows.append(dict(qid=mat, config="—", note=EXCLUDED[mat]))
        continue
    basin_s0 = RUNS / mat / "s0_configbasin/geoopt.out"
    if basin_s0.exists() and last_energy(basin_s0)[1]:
        # bare framework re-relaxed in the config basin (jobs 8061755-57) —
        # the consistent E_bind reference for materials whose original s0
        # reconstructed into a different basin
        e_s0, _ = last_energy(basin_s0)
    elif mat == "ea9f3ea":
        # its orientation configs ran UKS mult-13 (verified in geoopt.inp),
        # so the reference must be the R1-3 UKS s0, not the RKS screening s0
        e_s0, _ = last_energy(ROOT / "Review_one/new_calc/R1-3_spin_polarization/inputs/ea9f3ea/s0.out")
    else:
        e_s0, _ = last_energy(find_out(mat, "s0.out"))
    cfg_rows = []
    for cfg in CONFIGS:
        d = RUNS / mat / cfg
        if not (d / "geoopt.out").exists():
            continue
        e, conv = last_energy(d / "geoopt.out")
        oco, dcm, mel = geom_descriptors(last_frame(d / "geoopt-pos-1.xyz"))
        cfg_rows.append(dict(qid=mat, config=cfg.replace("s1_", ""), E_Ha=e,
                             conv=conv, OCO_deg=oco, dCM_A=dcm, metal=mel,
                             E_bind_eV=(e - e_s0 - e_co2) * HA2EV if e_s0 else None))
    if cfg_rows:
        emin = min(r["E_Ha"] for r in cfg_rows)
        basin_ok = min(r["E_bind_eV"] for r in cfg_rows) < 0.3
        for r in cfg_rows:
            r["dE_rel_eV"] = (r["E_Ha"] - emin) * HA2EV
            r["lowest"] = "yes" if r["E_Ha"] == emin else ""
            r["mode"] = "chem" if r["OCO_deg"] < 150 else "phys"
            if not basin_ok:
                # s0 reconstructed to a deeper framework basin during its own
                # geo-opt; the config framework never reached it, so E_bind is
                # not referable to s0. Orientation ranking (dE_rel) unaffected.
                r["E_bind_eV"] = None
                r["note"] = "E_bind omitted: framework basin differs from s0"
        rows.extend(cfg_rows)
    # s2 isomer
    iso = RUNS / mat / "s2_isomer/geoopt.out"
    if iso.exists():
        e_iso, conv = last_energy(iso)
        e_s2, _ = last_energy(find_out(mat, "s2.out"))
        s2rows.append(dict(qid=mat, E_iso_Ha=e_iso, E_native_Ha=e_s2,
                           dE_iso_vs_native_eV=(e_iso - e_s2) * HA2EV, conv=conv))

# ---------- write TSV ----------
OUT.mkdir(exist_ok=True)
cols = ["qid","config","metal","E_Ha","dE_rel_eV","E_bind_eV","OCO_deg","dCM_A","mode","lowest","conv","note"]
with (OUT / "site_orientation_table.tsv").open("w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(
            f"{r.get(c):.6f}" if isinstance(r.get(c), float) else str(r.get(c, ""))
            for c in cols) + "\n")
    f.write("\n# s2 protonation isomers (dE vs native s2, eV)\n")
    f.write("qid\tE_iso_Ha\tE_native_Ha\tdE_iso_vs_native_eV\tconv\n")
    for r in s2rows:
        f.write(f"{r['qid']}\t{r['E_iso_Ha']:.6f}\t{r['E_native_Ha']:.6f}"
                f"\t{r['dE_iso_vs_native_eV']:.3f}\t{r['conv']}\n")

# ---------- xlsx ----------
try:
    import openpyxl
    wb = openpyxl.Workbook()
    ws = wb.active; ws.title = "orientations"
    ws.append(cols)
    for r in rows:
        ws.append([round(r[c], 4) if isinstance(r.get(c), float) else r.get(c, "")
                   for c in cols])
    ws2 = wb.create_sheet("s2_isomers")
    ws2.append(["qid","E_iso_Ha","E_native_Ha","dE_iso_vs_native_eV","converged"])
    for r in s2rows:
        ws2.append([r["qid"], round(r["E_iso_Ha"],6), round(r["E_native_Ha"],6),
                    round(r["dE_iso_vs_native_eV"],3), r["conv"]])
    wb.save(OUT / "site_orientation_table.xlsx")
except ImportError:
    print("openpyxl unavailable — xlsx skipped")

# ---------- console summary ----------
print(f"CO2(g) reference: {e_co2:.6f} Ha")
print(f"{'qid':9s} {'cfg':8s} {'dErel':>6s} {'Ebind':>7s} {'OCO':>6s} {'d(M-C)':>7s} mode low conv")
for r in rows:
    if r.get("config") == "—":
        print(f"{r['qid']:9s} EXCLUDED: {r['note']}"); continue
    eb = f"{r['E_bind_eV']:7.2f}" if r["E_bind_eV"] is not None else "      —"
    print(f"{r['qid']:9s} {r['config']:8s} {r['dE_rel_eV']:6.2f} {eb} "
          f"{r['OCO_deg']:6.1f} {r['dCM_A']:7.2f} {r['mode']:4s} {r['lowest']:3s} {'Y' if r['conv'] else 'N'}"
          + (f"  [{r['note']}]" if r.get("note") else ""))
print("\ns2 isomers (dE vs native, eV):")
for r in s2rows:
    print(f"  {r['qid']:9s} {r['dE_iso_vs_native_eV']:+.2f}  conv={'Y' if r['conv'] else 'N'}")
