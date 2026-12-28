"""Applica a codice/cavbubble/dynamics.py (copia WP1) le modifiche WP10: equazione di Gilmore selezionabile (liq='km'|'gilmore'|'gilmore_full')."""
from pathlib import Path
p = Path(__file__).resolve().parent / "codice" / "cavbubble" / "dynamics.py"
s = p.read_text(encoding="utf-8")
assert "gilmore" not in s

def rep(old, new, count=1):
    global s
    assert old in s, old[:60]
    s = s.replace(old, new, count)

rep("from .properties import C_L, IDX, K_B, MASS, NAV_KMOL, NA, NU_L, RHO_L, SIGMA, vapour_pressure",
    "from .properties import C_L, IDX, K_B, MASS, NAV_KMOL, NA, NU_L, RHO_L, SIGMA, vapour_pressure\n\n"
    "# WP10: liquido di Tait per l'equazione di Gilmore (acqua): p + B = (P_ref + B) (rho/rho_ref)^n\n"
    "TAIT_N, TAIT_B, P_REF = 7.15, 3.046e8, 101325.0\nMU_L = NU_L * RHO_L")
rep("    n_vfloor: int = 0            # numero di valutazioni con V - B limitato dal pavimento (0 = mai)\n",
    "    n_vfloor: int = 0            # numero di valutazioni con V - B limitato dal pavimento (0 = mai)\n"
    "    liq: str = 'km'              # WP10: 'km' | 'gilmore' | 'gilmore_full'\n    tait: tuple = (TAIT_N, TAIT_B)\n")
rep("    def profile(self):", '''    def c_wall(self):
        """WP10: velocita' del suono nel liquido a parete (Tait, alla pressione di liquido p_L = P_b - 2 sigma/R - 4 mu Rdot/R); per 'km' e' C_L costante."""
        if self.liq == 'km':
            return np.full_like(self.R, C_L)
        n, B = self.tait
        pL = self.P - 2 * SIGMA / self.R - 4 * MU_L * self.Rdot / self.R
        c0 = np.sqrt(n * (P_REF + B) / RHO_L)
        return c0 * (np.maximum(pL + B, 1e-3 * B) / (P_REF + B)) ** ((n - 1) / (2 * n))

    def mach_wall(self):
        """WP10: Mach di parete |Rdot|/c(p_L) (per 'km' = |Rdot|/C_L, come mach())."""
        return np.abs(self.Rdot) / self.c_wall()

    def profile(self):''')
rep('eos="ideal", mech="gri30", eos_params=None):\n', 'eos="ideal", mech="gri30", eos_params=None, liq="km", tait=(TAIT_N, TAIT_B)):\n')
rep("        self.mech, self.n_vfloor = mech, 0\n",
    "        self.mech, self.n_vfloor = mech, 0\n        if liq not in ('km', 'gilmore', 'gilmore_full'):\n            raise ValueError(\"liq deve essere 'km', 'gilmore' o 'gilmore_full'\")\n        self.liq, self.tait = liq, tuple(tait)\n")
i0 = s.index("        ph1, ph2, ph3 = 1 - Rd / C_L")
i1 = s.index("        out = np.empty_like(y)")
s = s[:i0] + '''        if self.liq == "km":
            ph1, ph2, ph3 = 1 - Rd / C_L, 1 - Rd / (3 * C_L), 1 + Rd / C_L
            Rdd = (ph3 * (Pb - self.forcing(t)) / (ph1 * RHO_L * R) + dPb / (ph1 * RHO_L * C_L) - 4 * NU_L * Rd / (ph1 * R ** 2)
                   - 2 * SIGMA / (ph1 * RHO_L * R ** 2) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))
        else:
            Rdd = self._gilmore(t, R, Rd, Pb, dPb)
''' + s[i1:]
rep("    # ------------------------------------------------------------------ integrazione\n", '''    def _gilmore(self, t, R, Rd, Pb, dPb):
        """Equazione di Gilmore (Gilmore 1952; Keller-Kolodner) con entalpia di Tait:
          (1 - Rd/C) R Rdd + 3/2 (1 - Rd/(3C)) Rd^2 = (1 + Rd/C) H + (R/C)(1 - Rd/C) dH/dt,
          H = h(p_L) - h(P_inf(t)),  h(p) = n/(n-1) (P_ref+B)/rho_ref [((p+B)/(P_ref+B))^((n-1)/n) - 1],  C = c0 ((p_L+B)/(P_ref+B))^((n-1)/(2n)),
          p_L = P_b - 2 sigma/R - 4 mu Rd/R, rho(p) = rho_ref ((p+B)/(P_ref+B))^(1/n), c0^2 = n (P_ref+B)/rho_ref.
        'gilmore'      : dH/dt = (1/rho(p_L)) dP_b/dt (stessi termini trascurati del Keller-Miksis del codice: d(sigma, viscosita', P_inf)/dt non inclusi).
        'gilmore_full' : dH/dt completo: (1/rho(p_L)) dp_L/dt - (1/rho(P_inf)) dP_inf/dt, con d(4 mu Rd/R)/dt trattato in modo implicito in Rdd."""
        n, B = self.tait
        a = (n - 1) / n
        K = P_REF + B
        Pinf = self.forcing(t)
        pL = Pb - 2 * SIGMA / R - 4 * MU_L * Rd / R
        xL = max(pL + B, 1e-3 * B) / K
        xI = max(Pinf + B, 1e-3 * B) / K
        H = n / (n - 1) * K / RHO_L * (xL ** a - xI ** a)
        C = np.sqrt(n * K / RHO_L) * xL ** (a / 2)
        rho_w = RHO_L * xL ** (1 / n)
        lhs_extra = 0.0
        if self.liq == "gilmore":
            dH = dPb / rho_w
        else:
            dH = (dPb + 2 * SIGMA * Rd / R ** 2 + 4 * MU_L * Rd ** 2 / R ** 2) / rho_w
            h = 1e-5 * self.period if self.period else 1e-9
            dH -= (self.forcing(t + h) - self.forcing(t - h)) / (2 * h) / (RHO_L * xI ** (1 / n))
            lhs_extra = 4 * MU_L / (C * rho_w)
        return ((1 + Rd / C) * H + (R / C) * (1 - Rd / C) * dH - 1.5 * (1 - Rd / (3 * C)) * Rd ** 2) / ((1 - Rd / C) * (R + lhs_extra))

    # ------------------------------------------------------------------ integrazione
''')
rep("mass=self.mass_vec, b=eo.b_diag, eos=eo.kind, n_vfloor=self.n_vfloor)", "mass=self.mass_vec, b=eo.b_diag, eos=eo.kind, n_vfloor=self.n_vfloor, liq=self.liq, tait=self.tait)")
p.write_text(s, encoding="utf-8")
print("ok")
