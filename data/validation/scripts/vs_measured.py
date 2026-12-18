#!/usr/bin/env python3
"""Test the benchmark's features against MEASURED skipping efficiency.

The original benchmark used a weak label: "appears in a patent or is approved".
The eSkip-Finder export gives real skipping percentages, which is a much
stronger label -- but it carries a large source confound (each applicant shows
its own molecule favourably), so everything here is computed WITHIN matched
groups and only then aggregated.
"""
import csv, glob, os, sys, statistics as st, collections

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_table as B

MEAS = '/mnt/project-files/sequences/eskip/eskip_measurements.tsv'
SCANS = '/tmp/work/scans'

# ---- reference + scanned windows -------------------------------------------
seq, spans = B.load()
win = {}        # genomic (start,end) -> scan row
for f in glob.glob(f'{SCANS}/exon*.tsv'):
    for r in csv.DictReader(open(f), delimiter='\t'):
        win[(int(r['genomic_start']), int(r['genomic_end']))] = r
scanned_exons = {int(os.path.basename(f)[4:-4]) for f in glob.glob(f'{SCANS}/exon*.tsv')}

# ---- measurements ----------------------------------------------------------
rows = []
for r in csv.DictReader(open(MEAS), delimiter='\t'):
    if r.get('usable') != 'yes':
        continue
    if r.get('relation') not in ('=', ''):
        continue
    s = (r.get('sequence') or '').strip().upper().replace('U', 'T')
    if not s or set(s) - set('ACGT'):
        continue
    try:
        pct = float(r['pct_skipping'])
    except (ValueError, KeyError, TypeError):
        continue
    if not (0 <= pct <= 100):
        continue
    r['_seq'] = s
    r['_pct'] = pct
    r['_gc'] = (s.count('G') + s.count('C')) / len(s)
    r['_len'] = len(s)
    rows.append(r)

print(f'usable measurements with a sequence and a value: {len(rows)}')

# ---- map 25-mers onto scanned windows --------------------------------------
hits = 0
for r in rows:
    r['_feat'] = None
    if r['_len'] != 25:
        continue
    try:
        exon = int(r['target_exon'])
    except (ValueError, TypeError):
        continue
    if exon not in scanned_exons:
        continue
    target = B.rc(r['_seq'])
    i = seq.find(target)
    if i < 0:
        continue
    w = win.get((i + 1, i + 25))
    if w:
        r['_feat'] = w
        hits += 1
print(f'25-mers mapped onto a scanned window: {hits}')

# ---- within-group correlation ----------------------------------------------
def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                rk[order[k]] = avg
            i = j + 1
        return rk
    rx, ry = rank(xs), rank(ys)
    mx, my = st.mean(rx), st.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else None

KEY = ('source', 'chemistry', 'target_exon', 'concentration_uM',
       'cell_type', 'delivery', 'electroporation', 'transfection')

def within_group(pool, feature, minimum=4, require_len=False):
    groups = collections.defaultdict(list)
    for r in pool:
        k = tuple(r.get(c, '') for c in KEY)
        if require_len:
            k = k + (r['_len'],)
        groups[k].append(r)
    rhos, n_used = [], 0
    for k, g in groups.items():
        if len(g) < minimum:
            continue
        xs = [feature(r) for r in g]
        ys = [r['_pct'] for r in g]
        if len(set(xs)) < 2 or len(set(ys)) < 2:
            continue
        rho = spearman(xs, ys)
        if rho is not None:
            rhos.append(rho); n_used += len(g)
    return rhos, n_used

def report(label, rhos, n_used):
    if not rhos:
        print(f'  {label:30s} no comparable groups'); return
    pos = sum(1 for r in rhos if r > 0)
    print(f'  {label:30s} groups={len(rhos):4d} n={n_used:5d}  '
          f'median rho={st.median(rhos):+.3f}  positive: {pos}/{len(rhos)} '
          f'({100*pos/len(rhos):.0f}%)')

print('\n=== GC content vs measured skipping, within matched groups ===')
print('(matched on source, chemistry, exon, concentration, cell type, delivery)')
rhos, n = within_group(rows, lambda r: r['_gc'])
report('GC content', rhos, n)
rhos, n = within_group(rows, lambda r: r['_gc'], require_len=True)
report('GC content (length-matched)', rhos, n)
rhos, n = within_group(rows, lambda r: r['_len'])
report('length (positive control)', rhos, n)

feat_rows = [r for r in rows if r['_feat']]
print(f'\n=== OligoWalk terms vs measured skipping (25-mers, n={len(feat_rows)}) ===')
for term, note in [
        ('break_target', '+rho => MORE accessible sites skip better'),
        ('duplex',       '+rho => STRONGER binding skips better'),
        ('overall',      '+rho => better OligoWalk score skips better'),
]:
    # all three are energies where more negative = "more" of the thing.
    # negate so that larger value = more accessible / stronger / better score.
    rhos, n = within_group(feat_rows, lambda r, t=term: -float(r['_feat'][t]))
    if term == 'break_target':
        # break_target: 0 = no structure to open. Less negative = MORE accessible.
        # so accessibility increases as the raw value rises toward 0.
        rhos, n = within_group(feat_rows, lambda r: float(r['_feat']['break_target']))
    report(f'{term}', rhos, n)
    print(f'{"":32s} ({note})')

print(f'\n=== GC on the same 25-mer subset, for a like-for-like comparison ===')
rhos, n = within_group(feat_rows, lambda r: r['_gc'])
report('GC content', rhos, n)
