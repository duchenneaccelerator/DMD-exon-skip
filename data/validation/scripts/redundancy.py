#!/usr/bin/env python3
"""Two questions.

1. Do GC, length and position stack, or are they one signal in three costumes?
   They score 0.258, 0.258 and 0.251 -- suspiciously close.

2. Do the ESRseq ESE scores carry GC loading? GC-rich hexamers are common in
   ESE tables, so part of the ESE result may be the GC effect renamed.

Everything is measured within groups matched on source, chemistry, exon,
concentration, cell type and delivery, because source is a large confound.
"""
import csv, sys, collections, statistics as st

sys.path.insert(0, '/tmp/work')
sys.path.insert(0, '/home/user/dmd-exon-skip/src')
import build_table as B
from dmdskip.features import regulatory

MEAS = '/mnt/project-files/sequences/eskip/eskip_measurements.tsv'
KEY = ('source', 'chemistry', 'target_exon', 'concentration_uM',
       'cell_type', 'delivery', 'electroporation', 'transfection')

seq, spans = B.load()
TABLE = regulatory.load_scores('/home/user/dmd-exon-skip/data/esr/esrseq_scores.tsv')


# ---------------------------------------------------------------- stats utils
def ranks(v):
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


def pearson(x, y):
    mx, my = st.mean(x), st.mean(y)
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    den = (sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y)) ** 0.5
    return num / den if den else None


def spearman(x, y):
    return pearson(ranks(x), ranks(y))


def partial(rxy, rxz, ryz):
    """Spearman partial correlation of x,y controlling for z."""
    d = ((1 - rxz ** 2) * (1 - ryz ** 2)) ** 0.5
    return (rxy - rxz * ryz) / d if d else None


# ---------------------------------------------------------------- load + map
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
    target = B.rc(s)                       # the pre-mRNA sense site
    i = seq.find(target)
    if i < 0 or seq.find(target, i + 1) != -1:
        continue
    a, b = spans[exon - 1]
    centre = (i + 1 + i + len(s)) / 2
    rel = (centre - a) / (b - a)
    if not (-0.5 <= rel <= 1.5):
        continue
    feats = regulatory.features_for(target, TABLE)
    r['_pct'] = pct
    r['_gc'] = (s.count('G') + s.count('C')) / len(s)
    r['_len'] = float(len(s))
    r['_acc'] = -(centre - a)              # oriented: higher = nearer acceptor = better
    r['_ese_sum'] = feats.ese_sum
    r['_esr_sum'] = feats.esr_sum
    r['_esr_mean'] = feats.esr_mean
    r['_ese_density'] = feats.ese_density
    rows.append(r)

print(f'measurements mapped with all features: {len(rows)}\n')

# ============================================================ Q2 first (cheap)
print('=' * 70)
print('Q2. Do the ESRseq hexamer scores carry GC loading?')
print('=' * 70)
hexes = list(TABLE.items())
hgc = [(h.count('G') + h.count('C')) / 6 for h, _ in hexes]
hsc = [v for _, v in hexes]
print(f'  hexamers in table: {len(hexes)}')
print(f'  corr(hexamer GC, ESRseq score)         = {pearson(hgc, hsc):+.3f}  (Pearson)')
print(f'                                           {spearman(hgc, hsc):+.3f}  (Spearman)')
pos = [(g, s) for g, s in zip(hgc, hsc) if s > 0]
neg = [(g, s) for g, s in zip(hgc, hsc) if s < 0]
print(f'  mean GC of ENHANCER hexamers (n={len(pos)}): {st.mean([g for g, _ in pos]):.3f}')
print(f'  mean GC of SILENCER hexamers (n={len(neg)}): {st.mean([g for g, _ in neg]):.3f}')

print('\n  At the ASO level, across the mapped measurements:')
for name in ('_ese_sum', '_esr_sum', '_esr_mean', '_ese_density'):
    r = spearman([x[name] for x in rows], [x['_gc'] for x in rows])
    print(f'    corr({name[1:]:12s}, GC) = {r:+.3f}')

# ===================================================== within-group machinery
def groups_of(minimum=4, extra_key=()):
    g = collections.defaultdict(list)
    for r in rows:
        g[tuple(r.get(c, '') for c in KEY) + tuple(r[k] for k in extra_key)].append(r)
    return [v for v in g.values() if len(v) >= minimum]


def rho_within(gs, name):
    out = []
    for g in gs:
        xs = [r[name] for r in g]; ys = [r['_pct'] for r in g]
        if len(set(xs)) < 2 or len(set(ys)) < 2:
            continue
        v = spearman(xs, ys)
        if v is not None:
            out.append(v)
    return out


def summarise(label, vals):
    if not vals:
        print(f'  {label:38s} no comparable groups'); return
    pos_ = sum(1 for v in vals if v > 0)
    print(f'  {label:38s} groups={len(vals):4d}  median rho={st.median(vals):+.3f}  '
          f'positive {100*pos_/len(vals):3.0f}%')


gs = groups_of()
n_meas = sum(len(g) for g in gs)
print('\n' + '=' * 70)
print(f'Q1. Do GC, length and position stack?   ({len(gs)} groups, {n_meas} measurements)')
print('=' * 70)

print('\n  Each feature alone:')
for label, name in [('GC content', '_gc'), ('length', '_len'),
                    ('position (nearer acceptor)', '_acc'),
                    ('ESE sum', '_ese_sum')]:
    summarise(label, rho_within(gs, name))

print('\n  How correlated are the features WITH EACH OTHER, within groups?')
pairs = [('_gc', '_len'), ('_gc', '_acc'), ('_len', '_acc'),
         ('_ese_sum', '_gc'), ('_ese_sum', '_acc')]
for a, b_ in pairs:
    vals = []
    for g in gs:
        xs = [r[a] for r in g]; ys = [r[b_] for r in g]
        if len(set(xs)) < 2 or len(set(ys)) < 2:
            continue
        v = spearman(xs, ys)
        if v is not None:
            vals.append(v)
    if vals:
        print(f'    {a[1:]:9s} vs {b_[1:]:9s}  median rho={st.median(vals):+.3f}  '
              f'(n={len(vals)} groups)')

print('\n  Partial correlations with skipping, each controlling for the others:')
for target, ctrl in [('_gc', '_acc'), ('_acc', '_gc'), ('_gc', '_len'),
                     ('_len', '_gc'), ('_acc', '_len'),
                     ('_ese_sum', '_gc'), ('_gc', '_ese_sum')]:
    vals = []
    for g in gs:
        x = [r[target] for r in g]; y = [r['_pct'] for r in g]; z = [r[ctrl] for r in g]
        if min(len(set(x)), len(set(y)), len(set(z))) < 2:
            continue
        rxy, rxz, ryz = spearman(x, y), spearman(x, z), spearman(z, y)
        if None in (rxy, rxz, ryz):
            continue
        p = partial(rxy, rxz, ryz)
        if p is not None and abs(p) <= 1:
            vals.append(p)
    summarise(f'{target[1:]} controlling for {ctrl[1:]}', vals)

print('\n  Combined score (sum of within-group ranks) vs best single feature:')
combos = {
    'GC alone': ['_gc'],
    'position alone': ['_acc'],
    'GC + position': ['_gc', '_acc'],
    'GC + position + length': ['_gc', '_acc', '_len'],
    'GC + position + length + ESE': ['_gc', '_acc', '_len', '_ese_sum'],
}
for label, names in combos.items():
    vals = []
    for g in gs:
        ys = [r['_pct'] for r in g]
        if len(set(ys)) < 2:
            continue
        per = [ranks([r[n] for r in g]) for n in names]
        comb = [sum(p[i] for p in per) for i in range(len(g))]
        if len(set(comb)) < 2:
            continue
        v = spearman(comb, ys)
        if v is not None:
            vals.append(v)
    summarise(label, vals)
