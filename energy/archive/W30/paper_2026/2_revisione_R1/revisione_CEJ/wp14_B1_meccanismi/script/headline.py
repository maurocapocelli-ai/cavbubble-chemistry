import csv, numpy as np
from wp14_common import OUT
R = list(csv.DictReader(open(OUT / "table_floor_mech.csv", encoding="utf-8")))
def g(tag, dens, mode):
    return {r["mech"]: r for r in R if r["tag"] == tag and r["dens"] == dens and r["mode"] == mode}
def show(title, tag, dens, mode):
    d = g(tag, dens, mode)
    if not d: return
    base = d["gri30"]
    print(f"{title} [{tag} {dens} {mode}] Tc_max {float(base['Tc_max']):.0f} K  Mach {float(base['Mach']):.2f} phi {float(base['phi']):.2f} Wr {float(base['Wr']):.2f}")
    for m in ("gri30", "gri30_highT", "aramco3_C0C1", "usc2"):
        r = d[m]; print(f"   {m:14s} n_mean {float(r['n_mean']):.3e}  E {float(r['E']):.2f}  n/n_GRI {float(r['n_ratio']):.3f}  E/E_GRI {float(r['E_ratio']):.3f} extrap_init {r['thermo_extrap']}")
for tag, dens, lab in (("CO2|y0.2|vdw|150|1.5|6", "V", "vdW V min"), ("CO2|y0.2|ideal|500|2|3", "P", "ideal min"), ("CO2|y0.2|vdw|300|2|6", "P", "vdW P min"), ("CO2|y0.2|vdw|300|2|6", "V", "vdW V @300/2/6"), ("CO2|y0.2|vdw|500|2|3", "V", "vdW V @500/2/3"), ("H2|y0|vdw|200|3.2|16", "V", "H2 vdW V min"), ("H2|y0|ideal|200|3.2|16", "P", "H2 ideal min"), ("CO2|y0.1|vdw|300|2|6", "V", "y0.1 vdW V"), ("CO2|y0.1|ideal|300|2|6", "P", "y0.1 ideal")):
    for mode in ("frozen", "replay"):
        show(lab, tag, dens, mode)
# rebound minima points
print()
for tag, dens, lab in (("CO2|y0.2|vdw|300|3.2|10", "V", "rb vdW V min"), ("CO2|y0.2|vdw|150|2|7", "P", "rb vdW P min"), ("CO2|y0.2|ideal|300|2.5|5", "P", "rb ideal min")):
    show(lab, tag, dens, "replay")
# thermo extrap flags overall
import collections
c = collections.Counter((r["mech"], r["mode"], r["thermo_extrap"]) for r in R if r["mode"] in ("frozen",))
print(c)
# max Tc over CO2 y0.2 points, near-min list
print(sorted({(r["tag"], round(float(r["Tc_max"]))) for r in R if r["mech"] == "gri30" and r["mode"] == "frozen" and r["gas"] == "CO2" and r["y"] == "0.2" and r["dens"] in ("V","P")}, key=lambda x: x[1])[-3:])
print("Tc range CO2 y0.2 frozen minima region:", [ (r["tag"], r["dens"], round(float(r["Tc_max"]))) for r in R if r["mech"]=="gri30" and r["mode"]=="frozen" and r["gas"]=="CO2" and r["y"]=="0.2" and r["eos"]=="vdw" and r["dens"]=="V"])
print("H2 Tc:", [ (r["tag"], r["dens"], round(float(r["Tc_max"]))) for r in R if r["mech"]=="gri30" and r["mode"]=="frozen" and r["gas"]=="H2" and r["eos"]=="vdw" and r["dens"]=="V"])
