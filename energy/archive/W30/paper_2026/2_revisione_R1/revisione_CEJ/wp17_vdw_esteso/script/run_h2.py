"""WP12 pass 3: pavimento H2 (Ar-H2O, y = 0) con vdW sui punti della griglia di WP3 il cui pavimento naive ideale (frozen) e' entro un fattore 5 dal minimo naive ideale (137 punti su 571 validi: f 20-1000 kHz,
PA 1.2-3.2 atm, R0 2-25 um; gli altri punti sono > 5 volte peggio del minimo e non possono cambiare il minimo se il rapporto vdW/ideale resta entro un fattore 5). Frozen V e P (naive + per ciclo) e rebound naive V.
Uso: python run_h2.py"""
import csv

from wp12_common import AR, KWH, M_H2, OUT, REV, WP3_DATA, read_csv, run_jobs


def selection():
    v = []
    for x in read_csv(WP3_DATA / "floor_h2.csv"):
        if x.get("error") or not isinstance(x.get("W_J"), float) or not isinstance(x.get("H2_fz"), float) or not isinstance(x.get("Tc_K"), float):
            continue
        if x["H2_fz"] > 0 and x["Tc_K"] > 400:
            v.append((x["W_J"] / (x["H2_fz"] * M_H2 * KWH), x["f_kHz"], x["PA_atm"], x["R0_um"]))
    v.sort()
    return [a for a in v if a[0] < 5 * v[0][0]]


def main():
    sel = selection()
    jobs = [dict(tag=f"vdw|ArH2O_y0|{f:g}|{pa:g}|{R:g}|300", label="h2", eos="vdw", gas="ArH2O_y0", comp=AR, R0_um=R, f_kHz=f, PA_atm=pa, T=300.0,
                 modes=(("frozen", "fz"),), rb_naive_V=True, cyc=True) for e, f, pa, R in sel]
    have = set()
    for nm in ("key", "extra"):
        for r in csv.DictReader(open(REV / "wp3b_pavimento_vdw" / "data" / f"{nm}.csv", encoding="utf-8")):
            if r["eos"] == "vdw" and r["gas"] == "ArH2O_y0" and float(r["T_liquid"]) == 300.0 and not r["err"].startswith("ERR"):
                have.add(r["tag"])
    print(f"H2: {len(jobs)} punti selezionati, {sum(j['tag'] in have for j in jobs)} gia' in wp3b (non copiati: li ricalcolo per uniformita' solo se assenti in seed)", flush=True)
    run_jobs(jobs, OUT / "h2_vdw.csv", workers=2)


if __name__ == "__main__":
    main()
