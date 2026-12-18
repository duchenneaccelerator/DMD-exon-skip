#!/usr/bin/env python3
"""Does OligoWalk accessibility separate known-good ASOs from background windows?

For each known ASO, find the scanned 25-mer window best matching its target
site, then ask where that window ranks among all windows in the same exon.

Three scores are compared so we can see which term, if any, carries signal:
  overall       = duplex + structure penalties (OligoWalk's headline number)
  break_target  = cost of opening the target's own structure (pure accessibility)
  duplex        = oligo:target affinity alone (no structure)

A positive result on `overall` alone would be ambiguous, because the patent
oligos cluster near the exon 5' end by design. So each ASO is also ranked
against a POSITION-MATCHED null: only windows at a similar relative position
within the exon context.
"""
import csv, glob, os, sys, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
SCANS = '/tmp/work/scans'
SETTSV = '/tmp/work/dmd_aso_validation_set.tsv'

scans = {}
for f in glob.glob(f'{SCANS}/exon*.tsv'):
    rows = list(csv.DictReader(open(f), delimiter='\t'))
    for r in rows:
        for k in ('overall', 'duplex', 'break_target'):
            r[k] = float(r[k])
        r['pos_in_ctx'] = int(r['pos_in_ctx'])
        r['genomic_start'] = int(r['genomic_start'])
        r['genomic_end'] = int(r['genomic_end'])
    scans[int(rows[0]['exon'])] = rows

asos = list(csv.DictReader(open(SETTSV), delimiter='\t'))

def pct_rank(value, pool, lower_is_better=True):
    """Percent of pool this value beats. 100 = best in pool."""
    if len(pool) < 2:
        return None
    if lower_is_better:
        better = sum(1 for v in pool if v > value)
    else:
        better = sum(1 for v in pool if v < value)
    return 100.0 * better / (len(pool) - 1)

results = []
for a in asos:
    exon = int(a['target_exon'])
    rows = scans.get(exon)
    if not rows:
        continue
    lo, hi = (int(x) for x in a['target_coords_NG_012232_1'].split('-'))
    centre = (lo + hi) / 2
    w = min(rows, key=lambda r: abs((r['genomic_start'] + r['genomic_end']) / 2 - centre))
    offset = abs((w['genomic_start'] + w['genomic_end']) / 2 - centre)
    if offset > 12:          # no comparable window in the scanned context
        continue
    n = len(rows)
    rel = (w['pos_in_ctx'] - 1) / (n - 1)
    # position-matched pool: windows at similar relative position in this exon
    band = [r for r in rows if abs((r['pos_in_ctx'] - 1) / (n - 1) - rel) <= 0.10]
    rec = dict(aso_id=a['aso_id'], exon=exon, rel_pos=rel,
               n_windows=n, n_band=len(band), approved=not a['aso_id'].startswith('US'))
    for term in ('overall', 'duplex', 'break_target'):
        # break_target is a penalty: less negative = more accessible = better
        lower_better = term != 'break_target'
        rec[f'{term}_pct'] = pct_rank(w[term], [r[term] for r in rows], lower_better)
        rec[f'{term}_pct_matched'] = pct_rank(w[term], [r[term] for r in band], lower_better)
        rec[term] = w[term]
    results.append(rec)

def report(label, vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        print(f'{label:34s}  no data'); return
    med = st.median(vals)
    above = sum(1 for v in vals if v > 50)
    # two-sided sign test vs median 50
    n = len(vals)
    print(f'{label:34s}  n={n:3d}  median percentile={med:5.1f}  '
          f'above-50: {above}/{n} ({100*above/n:.0f}%)')

print(f'Matched {len(results)} of {len(asos)} ASOs to a scanned window\n')
print('Rank of known ASO windows among ALL windows in the same exon')
print('(50 = no better than a random window; 100 = best window in the exon)\n')
for term in ('overall', 'duplex', 'break_target'):
    report(f'  {term}', [r[f'{term}_pct'] for r in results])
print('\nAgainst a POSITION-MATCHED null (same relative position in exon)\n')
for term in ('overall', 'duplex', 'break_target'):
    report(f'  {term}', [r[f'{term}_pct_matched'] for r in results])

appr = [r for r in results if r['approved']]
print(f'\nThe four approved drugs on their own (n={len(appr)}):')
for r in appr:
    print(f"  {r['aso_id']:13s} exon {r['exon']:2d}  overall={r['overall_pct']:5.1f} pct  "
          f"matched={r['overall_pct_matched']:5.1f} pct  "
          f"accessibility={r['break_target_pct']:5.1f} pct")

print('\nWhere the known ASOs sit in the exon (relative position 0=5\u2032 end):')
rels = sorted(r['rel_pos'] for r in results)
print(f"  median={st.median(rels):.2f}  "
      f"in first third: {sum(1 for r in rels if r < 0.33)}/{len(rels)}")

with open('/tmp/work/benchmark_results.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(results[0].keys()), delimiter='\t')
    w.writeheader(); w.writerows(results)
print('\nwrote /tmp/work/benchmark_results.tsv')
