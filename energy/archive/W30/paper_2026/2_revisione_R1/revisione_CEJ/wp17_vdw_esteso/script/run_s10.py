"""WP12: righe di Tab. S10 con vdW (R0 = 4.5 um, 12 frequenze x 5 ampiezze) per Ar-CO2 y = 0.2 e N2-CO2 y = 0.2 (gli altri tre gas di S10 non sono ricalcolati). Frozen V e P, nessun replay ne' per ciclo."""
from wp12_common import OUT, ar_co2, run_jobs

FS = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)


def jobs():
    j = []
    for gas, comp in (("ArCO2_y0.2", ar_co2(0.2)), ("N2CO2_y0.2", [1e-4, 0.7999, 0.0, 0.2])):
        for f in FS:
            for pa in PAS:
                j.append(dict(tag=f"vdw|{gas}|{f:g}|{pa:g}|4.5|300", label="s10", eos="vdw", gas=gas, comp=comp, R0_um=4.5, f_kHz=f, PA_atm=pa, T=300.0, modes=(("frozen", "fz"),), cyc=False))
    return j


if __name__ == "__main__":
    run_jobs(jobs(), OUT / "s10_vdw.csv", workers=2)
