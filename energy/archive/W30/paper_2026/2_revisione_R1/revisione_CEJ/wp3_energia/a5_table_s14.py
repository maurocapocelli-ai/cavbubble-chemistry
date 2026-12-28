"""Compito 5 (R2-8): ricalcolo di Tab. S14 (fattori sul costo del CO per i dati di Henglein, 300 kHz, R0 5 um) e confronto single-bubble vs popolazione/apparato.
Ingressi storici (sola lettura): OLD/pop_henglein.csv (composizione), OLD/val_abs_henglein.csv (trattamento), OLD/pop_lognormal.csv (distribuzione dei nuclei), OLD/energy_cap.csv (popolazione: eps_M/W).
Il costo a frequenza abbinata e' E = eps_M/(n M): scala come 1/n a eps fisso. 'Spread' = rapporto tra il costo massimo e il minimo nell'intervallo dell'input, gli altri input al valore di base.
Il fattore di vapore (beta 0.1-10) e quelli dell'apparato (efficienza elettrico-acustica 1.5-3, area 3-10 cm2) NON sono ricalcolabili dai dati disponibili: sono i valori di Tab. S14 (indicati)."""
import math

from wp3_common import OLD, OUT, read_csv, write_csv


def main():
    rows = []
    # composizione: CO a R0 = 5 um, 300 kHz, y = 0.02 (S = 2) e 0.2 (S = 26); costo ~ 1/n
    ph = [r for r in read_csv(OLD / "pop_henglein.csv") if abs(r["R0_um"] - 5.0) < 1e-9 and r["tag"] in ("H_y0.02", "H_y0.2")]
    d = {r["tag"]: r for r in ph}
    comp = [d["H_y0.02"][f"CO_{m}"] and d["H_y0.2"][f"CO_{m}"] / d["H_y0.02"][f"CO_{m}"] for m in ("fz", "rb")]
    rows.append(dict(input="Composition of the active bubble (S = 2-26)", group="single-bubble", lo=min(comp), hi=max(comp), spread_lo=min(comp), spread_hi=max(comp),
                     source="pop_henglein.csv: CO(y=0.2)/CO(y=0.02) at R0=5 um, frozen %.2f, rebound %.2f" % tuple(comp)))
    # vapore: valore di tabella
    rows.append(dict(input="Vapour-supply factor (beta = 0.1-10)", group="single-bubble", lo=0.7, hi=5.0, spread_lo=5 / 0.7, spread_hi=5 / 0.7, source="Tab. S14 (not recomputable from the data folder)"))
    # trattamento chimico: Henglein CO per bolla
    ab = {r["treatment"]: r["CO_per_bubble"] for r in read_csv(OLD / "val_abs_henglein.csv")}
    ch = [ab["frozen"] / ab["rebound"], ab["frozen"] / ab["coupled"]]
    rows.append(dict(input="Post-collapse chemistry (frozen, rebound, coupled)", group="single-bubble", lo=1.0, hi=max(ch), spread_lo=min(ch), spread_hi=max(ch),
                     source="val_abs_henglein.csv: CO frozen/rebound %.2f, frozen/coupled %.2f" % tuple(ch)))
    # nuclei: log-normali, mediana 3-8 um, sigma_g 1.3-1.6 (colonna n_ratio_ref = <n>/n(5 um))
    ln = [r for r in read_csv(OLD / "pop_lognormal.csv") if r["case"].startswith("Henglein CO, y=0.2") and r["median_um"] in (3.0, 5.0, 8.0) and r["sigma_g"] in (1.3, 1.6)]
    cost = [1.0 / r["n_ratio_ref"] for r in ln]
    ln_all = [r for r in read_csv(OLD / "pop_lognormal.csv") if r["case"].startswith("Henglein CO, y=0.2")]
    cost_all = [1.0 / r["n_ratio_ref"] for r in ln_all]
    rows.append(dict(input="Size of the nuclei (log-normal, sigma_g 1.3-1.6, median 3-8 um)", group="single-bubble", lo=min(cost), hi=max(cost), spread_lo=max(cost) / min(cost), spread_hi=max(cost) / min(cost),
                     source="pop_lognormal.csv, CO y=0.2, frozen+rebound: cost factor 1/n_ratio %.2f-%.2f; all medians 2-8, sigma_g 1-2: %.2f-%.2f (spread %.0f)" % (min(cost), max(cost), min(cost_all), max(cost_all), max(cost_all) / min(cost_all))))
    # popolazione: eps_M / W a 300 kHz (CO)
    ec = [r for r in read_csv(OLD / "energy_cap.csv") if r["experiment"].startswith("Henglein CO")][0]
    rows.append(dict(input="Bubble population (power cap to Merouani et al.)", group="population/apparatus", lo=ec["eps_over_W"], hi=ec["eps_over_W"], spread_lo=ec["eps_over_W"], spread_hi=ec["eps_over_W"],
                     source="energy_cap.csv: eps_M/W = %.0f (CO); H2 %.0f" % (ec["eps_over_W"], [r for r in read_csv(OLD / "energy_cap.csv") if r["experiment"].startswith("Henglein H2")][0]["eps_over_W"])))
    rows.append(dict(input="Electric power of the quartz to acoustic power", group="population/apparatus", lo=1.5, hi=3.0, spread_lo=2.0, spread_hi=2.0, source="Tab. S14 (assumed, [24] gives only electric power)"))
    rows.append(dict(input="Irradiated area (3-10 cm2)", group="population/apparatus", lo=1.0, hi=10 / 3, spread_lo=10 / 3, spread_hi=10 / 3, source="Tab. S14 (assumed range)"))
    write_csv(OUT / "table_s14_recomputed.csv", rows)
    print("| input | group | cost factor (lo-hi) | spread max/min | source |\n|---|---|---|---|---|")
    for r in rows:
        sp = f"{r['spread_lo']:.3g}" if abs(r["spread_lo"] - r["spread_hi"]) < 1e-9 else f"{r['spread_lo']:.3g}-{r['spread_hi']:.3g}"
        print(f"| {r['input']} | {r['group']} | {r['lo']:.3g}-{r['hi']:.3g} | {sp} | {r['source']} |")
    # prodotti
    def prod(group, which):
        p = 1.0
        for r in rows:
            if r["group"] == group:
                p *= r["spread_lo" if which == "lo" else "spread_hi"]
        return p
    sb_lo, sb_hi = prod("single-bubble", "lo"), prod("single-bubble", "hi")
    pa_lo, pa_hi = prod("population/apparatus", "lo"), prod("population/apparatus", "hi")
    pop = 441.6
    print(f"\nProdotto degli spread single-bubble: {sb_lo:.0f}-{sb_hi:.0f} ({math.log10(sb_lo):.2f}-{math.log10(sb_hi):.2f} decadi)")
    print(f"Popolazione sola: {pop:.0f} ({math.log10(pop):.2f} decadi); popolazione + apparato (efficienza 1.5-3 -> spread 2, area 3.3): {pa_lo:.0f}-{pa_hi:.0f} ({math.log10(pa_lo):.2f}-{math.log10(pa_hi):.2f} decadi)")
    print(f"Prodotto totale: {sb_lo * pa_lo:.2g}-{sb_hi * pa_hi:.2g} ({math.log10(sb_lo * pa_lo):.2f}-{math.log10(sb_hi * pa_hi):.2f} decadi)")
    # in quadratura logaritmica (fattori indipendenti, 1 sigma ~ meta' dell'intervallo): larghezza tipica
    lq = lambda rs: math.sqrt(sum((math.log10(r) / 2) ** 2 for r in rs))  # noqa: E731
    print("Larghezza logaritmica in quadratura (meta' intervallo, decadi): single-bubble %.2f, popolazione+apparato %.2f" % (
        lq([r['spread_hi'] for r in rows if r['group'] == 'single-bubble']), lq([r['spread_hi'] for r in rows if r['group'] != 'single-bubble'])))


if __name__ == "__main__":
    main()
    # Tab. S14 cosi' com'e' scritta nel supplementary (spread = rapporto tra gli estremi dell'intervallo di ciascun fattore)
    as_lo = 6 * (5 / 0.7) * 1.5 * (4 / 0.3)
    as_hi = 7 * (5 / 0.7) * 1.6 * (4 / 0.3)
    pa_w = 400 * 2 * (10 / 3)
    print(f"\nTab. S14 come scritta: single-bubble {as_lo:.0f}-{as_hi:.0f} ({math.log10(as_lo):.2f}-{math.log10(as_hi):.2f} decadi); popolazione 400 ({math.log10(400):.2f}); "
          f"popolazione+apparato {pa_w:.0f} ({math.log10(pa_w):.2f}); totale {as_lo * pa_w:.2g}-{as_hi * pa_w:.2g} ({math.log10(as_lo * pa_w):.2f}-{math.log10(as_hi * pa_w):.2f} decadi)")
