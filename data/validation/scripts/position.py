#!/usr/bin/env python3
"""Does an ASO's position within its target exon predict measured skipping?

Candidate generation currently searches whole exons. If efficacy concentrates
near the acceptor site, that is a usable prior. Tested within groups matched on
source, chemistry, exon, concentration, cell type and delivery, because source
is a large confound in this dataset.
"""
import csv, sys, collections, statistics as st
sys.path.insert(0, '/tmp/work')
import build_table as B
from vs_measured import spearman, within_group, report, KEY  # reuse

seq, spans = B.load()
MEAS = '/mnt/project-files/sequences/eskip/eskip_measurements.tsv'

rows = []
for r in csv.DictReader(open(MEAS), delimiter='\t'):
    if r.get('usable') != 'yes' or r.get('relation') not in ('=', ''):
        continue
    s = (r.get('sequence') or '').strip().upper().replace('U', 'T')
    if not s or set(s) - set('ACGT'):
        continue
    try:
        pct = float(r['pct_skipping']); exon = int(r['target_exon'])
    except (ValueError, KeyError, TypeError):
        continue
    if not (0 <= pct <= 100) or not (1 <= exon <= 79):
        continue
    target = B.rc(s)
    i = seq.find(target)
    if i < 0 or seq.find(target, i + 1) != -1:
        continue                       # unmapped or not unique
    lo, hi = i + 1, i + len(s)
    a, b = spans[exon - 1]
    centre = (lo + hi) / 2
    r['_pct'] = pct; r['_len'] = len(s)
    r['_rel'] = (centre - a) / (b - a)          # 0 = acceptor end, 1 = donor end
    r['_d_acc'] = centre - a                     # nt from exon 5' end
    r['_d_don'] = b - centre
    r['_crosses'] = 1 if (lo < a or hi > b) else 0
    # drop deep-intronic ASOs whose unique match lies far outside the target exon
    if not (-0.5 <= r['_rel'] <= 1.5):
        continue
    rows.append(r)

print(f'measurements uniquely mapped to a position: {len(rows)}')
print(f'  crossing an exon boundary: {sum(r["_crosses"] for r in rows)}')

print('\n=== position vs measured skipping, within matched groups ===')
for label, fn in [
    ('relative position (0=5\u2032)', lambda r: r['_rel']),
    ('distance from acceptor (nt)', lambda r: r['_d_acc']),
    ('distance from donor (nt)',    lambda r: r['_d_don']),
    ('crosses a boundary (0/1)',    lambda r: r['_crosses']),
]:
    rhos, n = within_group(rows, fn)
    report(label, rhos, n)

print('\n=== mean skipping by position quintile (raw, NOT confound-controlled) ===')
bins = collections.defaultdict(list)
for r in rows:
    bins[min(int(r['_rel'] * 5), 4)].append(r['_pct'])
for k in sorted(bins):
    v = bins[k]
    print(f'  {k/5:.1f}-{(k+1)/5:.1f}  n={len(v):5d}  mean={st.mean(v):5.1f}%  median={st.median(v):5.1f}%')
