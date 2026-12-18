import csv, statistics as st
from collections import defaultdict
rows=[r for r in csv.DictReader(open('/mnt/project-files/sequences/eskip/eskip_measurements.tsv'),delimiter='\t') if r['usable']=='yes']
for r in rows:
    r['len']=int(r['length']); r['pct']=float(r['pct_skipping'])

# approved drugs
drugs={'ETEPLIRSEN':'CTCCAACATCAAGGAAGATGGCATTTCTAG',
 'GOLODIRSEN':'GTTGCCTCCGGTTCTGAAGGTGTTC',
 'VILTOLARSEN':'CCTCCGGTTCTGAAGGTGTTC',
 'CASIMERSEN':'CAATGCCATCCTGGAGTTCCTG'}
print('=== approved drugs in the database ===')
for name,seq in drugs.items():
    sub=[r for r in rows if r['sequence']==seq]
    print(f'\n{name} ({len(seq)} nt) exon {sub[0]["target_exon"] if sub else "?"} : {len(sub)} measurements')
    if not sub: continue
    bychem=defaultdict(list)
    for r in sub: bychem[(r['chemistry'],r['concentration_uM'],r['delivery'])].append(r['pct'])
    for k in sorted(bychem, key=lambda k:(k[0],float(k[1] or 0))):
        v=bychem[k]
        print(f'   {k[0]:16s} conc={k[1] or "?":>7s} uM  {k[2]:15s} n={len(v):3d} median={st.median(v):5.1f} max={max(v):5.1f}')

print('\n\n=== exon 53 PMO, matched conditions, by length ===')
e53=[r for r in rows if r['target_exon']=='53' and r['chemistry']=='PMO']
g=defaultdict(list)
for r in e53: g[(r['source'],r['concentration_uM'],r['delivery'],r['cell_type'])].append(r)
for k,v in sorted(g.items(), key=lambda kv:-len({x['len'] for x in kv[1]}))[:4]:
    lens=sorted({x['len'] for x in v})
    if len(lens)<3: continue
    print(f'\n  source={k[0][:40]} conc={k[1]} delivery={k[2]}')
    bl=defaultdict(list)
    for x in v: bl[x['len']].append(x['pct'])
    for L in sorted(bl): print(f'    {L:3d} nt  n={len(bl[L]):3d}  median={st.median(bl[L]):5.1f}  max={max(bl[L]):5.1f}')

print('\n\n=== within-group length effect (same chem/exon/source/conc/delivery/cells) ===')
for chem in ['PMO','2OMe']:
    groups=defaultdict(list)
    for r in rows:
        if r['chemistry']!=chem: continue
        groups[(r['target_exon'],r['source'],r['concentration_uM'],r['delivery'],r['cell_type'])].append(r)
    slopes=[];ns=0;tot=0
    pooled=defaultdict(list)
    for k,v in groups.items():
        lens={x['len'] for x in v}
        if len(lens)<3 or len(v)<6: continue
        ns+=1; tot+=len(v)
        mx=st.mean([x['len'] for x in v]); my=st.mean([x['pct'] for x in v])
        num=sum((x['len']-mx)*(x['pct']-my) for x in v); den=sum((x['len']-mx)**2 for x in v)
        if den>0: slopes.append(num/den)
        # centre each group then pool by length
        for x in v: pooled[x['len']].append(x['pct']-my)
    print(f'\n {chem}: {ns} comparable groups, {tot} measurements')
    print(f'   median within-group slope: {st.median(slopes):+.2f} %-skipping per nt  (n groups={len(slopes)})')
    pos=sum(1 for s in slopes if s>0)
    print(f'   groups with positive slope: {pos}/{len(slopes)}')
    print('   group-centred mean by length:')
    for L in sorted(pooled):
        if len(pooled[L])<10: continue
        print(f'     {L:3d} nt  n={len(pooled[L]):4d}  centred mean={st.mean(pooled[L]):+6.1f}')
