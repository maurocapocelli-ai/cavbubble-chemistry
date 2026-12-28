import csv,glob
rows=[]
for fn in glob.glob('wp17_vdw_esteso/data/h2_*vdw.csv')+glob.glob('wp12_mappa_vdw/data/h2_vdw.csv')+glob.glob('wp17_vdw_esteso/data/h2_idsel.csv')+glob.glob('wp17_vdw_esteso/data/h2_rbsel.csv'):
    for r in csv.DictReader(open(fn)):
        rows.append((fn,r))
print(len(rows))
M=2.016e-3
out={}
for fn,r in rows:
    try:
        W=[float(r[f'W{k}']) for k in (5,6,7)]
        n=[float(r.get(f'H2_fz_V_c{k}') or r.get(f'H2_fz_P_c{k}')) for k in (5,6,7)]
    except Exception as e:
        continue
    E=sum(W)/sum(n)/M/3.6e6
    key=(r['eos'],float(r['f_kHz']),float(r['PA_atm']),float(r['R0_um']))
    out[key]=(E,max(W)/min(W),float(r['max_Mach']),fn.split('/')[-1],r.get('T_liquid'))
for eos in ('vdw','ideal'):
    L=sorted([(v[0],k,v) for k,v in out.items() if k[0]==eos])[:16]
    for E,k,v in L: print(eos,k[1:],'E=%.0f Wr=%.1f M=%.2f'%(E,v[1],v[2]),v[3],v[4])
