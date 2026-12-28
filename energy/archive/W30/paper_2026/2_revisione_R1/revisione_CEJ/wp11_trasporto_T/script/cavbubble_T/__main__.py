"""Uso rapido: python -m cavbubble --f 26.5 --PA 1.2 --R0 4.5 --y 0.2 [--carrier Ar|N2] [--beta 1] [--T 300] [--coupled]"""
import argparse

from . import Bubble, mix, post_collapse

ap = argparse.ArgumentParser(description="Una bolla in campo acustico: dinamica + chimica post-collasso (GRI-Mech 3.0)")
ap.add_argument("--f", type=float, required=True, help="frequenza (kHz)")
ap.add_argument("--PA", type=float, required=True, help="ampiezza di pressione (atm)")
ap.add_argument("--R0", type=float, required=True, help="raggio iniziale (um)")
ap.add_argument("--y", type=float, default=0.2, help="frazione di CO2 nel nucleo")
ap.add_argument("--carrier", default="Ar", choices=["Ar", "N2"])
ap.add_argument("--beta", type=float, default=1.0, help="fattore di apporto di vapore (0 = nessuno scambio, 1 = base)")
ap.add_argument("--T", type=float, default=300.0, help="temperatura del liquido (K)")
ap.add_argument("--cycles", type=int, default=5)
ap.add_argument("--coupled", action="store_true", help="aggiunge la cinetica accoppiata (lento, ~30 s)")
a = ap.parse_args()

b = Bubble(mix(a.y, a.carrier), a.R0 * 1e-6, f_kHz=a.f, PA_atm=a.PA, T_liquid=a.T, beta=a.beta)
res = b.solve(n_cycles=a.cycles)
print(f"R_max/R_0 = {res.R.max() / res.R[0]:.2f}   R_min = {res.R.min() * 1e6:.3f} um   T_max = {res.T.max():.0f} K   P_max = {res.P.max() / 1e9:.2f} GPa")
for mode in ("frozen", "replay"):
    r = post_collapse(res.profile(), mode)
    print(f"{mode:7s}: CO = {r['mol_CO']:.3e} mol   H2 = {r['mol_H2']:.3e} mol   OH = {r['mol_OH']:.3e} mol  (T_collapse = {r['T_collapse_K']:.0f} K)")
if a.coupled:
    c = Bubble(mix(a.y, a.carrier), a.R0 * 1e-6, f_kHz=a.f, PA_atm=a.PA, T_liquid=a.T, beta=a.beta, mode="coupled").solve(n_cycles=a.cycles)
    names = list(c.species)
    print(f"coupled: CO = {c.N[names.index('CO'), -1] / 6.02214076e23:.3e} mol   H2 = {c.N[names.index('H2'), -1] / 6.02214076e23:.3e} mol  (T_max = {c.T.max():.0f} K)")
