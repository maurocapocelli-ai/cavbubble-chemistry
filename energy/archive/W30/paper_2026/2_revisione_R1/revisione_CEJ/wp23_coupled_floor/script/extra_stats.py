"""Extra statistics: steady-state (cycles 6-8) coupled yield, effect of the reaction on W and on Tmax, strongest cycle of the coupled run. Writes data/extra_stats.md."""
import numpy as np
import analyze as A
rows = A.load("results_main.jsonl") + A.load("results_grid.jsonl") + A.load("results_yvar2.jsonl")
md = []
def med(v):
    v = np.array([x for x in v if x is not None and np.isfinite(x)], float)
    return f"n={len(v)} min {v.min():.3g} median {np.median(v):.3g} max {v.max():.3g}" if len(v) else "n=0"
for grp, prod in (("a_top12", "CO"), ("c_h2", "H2"), ("b_henglein", "CO"), ("b_henglein", "H2")):
    for eos in ("vdw", "ideal"):
        s = [r for r in rows if r.get("group") == grp and r["eos"] == eos and r.get("product") == prod and r.get("cpl_ok")]
        if not s: continue
        ns = [r.get("cpl_dn_ss_sum") for r in s]
        nfr = [r.get("fr_n") for r in s]
        md.append(f"- {grp} {prod} {eos} (n={len(s)}): steady net yield of cycles 6-8 (sum of three cycles) <= 0 in {sum(1 for x in ns if x is not None and x <= 0)}; "
                  f"ratio steady (per cycle mean) / fresh-gas yield: {med([ (x/3)/f for x,f in zip(ns,nfr) if x is not None and f])}; "
                  f"W_cpl/W_chem-free {med([r['cpl_W_J']/r['W_J'] for r in s])}; Tmax_cpl/Tmax_chem-free {med([r['cpl_Tmax_K']/r['Tmax_K'] for r in s])}; "
                  f"inventory after 5 cycles / fresh-gas yield of the strongest collapse {med([r['cpl_inv_5cycles_mol']/r['fr_n'] for r in s if r.get('fr_n')])}; "
                  f"coupled strongest collapse in cycle 1-5: {sorted(r['cpl_i_star_cycle'] for r in s)}; same cycle as chemistry-free run: {sum(1 for r in s if r['cpl_i_star_cycle']==r['i_star_cycle']+1)}/{len(s)}")
open(A.DATA / "extra_stats.md", "w").write("\n".join(md))
print("\n".join(md))
