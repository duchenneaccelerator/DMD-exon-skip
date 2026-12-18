#!/usr/bin/env python3
"""Emit the validation ASO table as TSV, with provenance for every row."""
import csv, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_table as B

seq, spans = B.load()

COLS = ['aso_id', 'sequence_5to3', 'length_nt', 'chemistry', 'target_exon',
        'oligo_name', 'annealing_site', 'target_coords_NG_012232_1',
        'target_coords_note', 'source_document', 'source_locator',
        'reported_skipping_efficiency', 'confidence', 'provenance_note']

rows = []

# ---------- 1. Approved drugs ----------
DRUGS = [
    # name, sequence (DNA alphabet as written for PMO), exon, chemistry, note
    ('eteplirsen',  'CTCCAACATCAAGGAAGATGGCATTTCTAG', 51, 'phosphorodiamidate morpholino oligomer (PMO)',
     'FDA accelerated approval 2016 (Exondys 51)'),
    ('golodirsen',  'GTTGCCTCCGGTTCTGAAGGTGTTC',      53, 'phosphorodiamidate morpholino oligomer (PMO)',
     'FDA accelerated approval 2019 (Vyondys 53)'),
    ('viltolarsen', 'CCTCCGGTTCTGAAGGTGTTC',          53, 'phosphorodiamidate morpholino oligomer (PMO)',
     'FDA accelerated approval 2020 (Viltepso)'),
    ('casimersen',  'CAATGCCATCCTGGAGTTCCTG',         45, 'phosphorodiamidate morpholino oligomer (PMO)',
     'FDA accelerated approval 2021 (Amondys 45)'),
]

for name, s, exon, chem, approval in DRUGS:
    target = B.rc(s)
    i = seq.find(target)
    assert i >= 0 and seq.find(target, i + 1) == -1, f'{name}: not a unique hit'
    lo, hi = i + 1, i + len(s)
    a, b = spans[exon - 1]
    assert lo <= b and hi >= a, f'{name}: window does not overlap exon {exon}'

    def acc(p):
        """Genomic position -> acceptor-frame coordinate (no zero position)."""
        return p - a + 1 if p >= a else p - a

    def fmt(n):
        return f'{n:+03d}'

    oligo_name = f'H{exon}A({fmt(acc(lo))}{fmt(acc(hi))})'
    site = ('exon-internal (ESE region)' if lo >= a
            else 'spans intron/exon boundary at the acceptor site')
    rows.append(dict(
        aso_id=name,
        sequence_5to3=s,
        length_nt=len(s),
        chemistry=chem,
        target_exon=exon,
        oligo_name=oligo_name,
        annealing_site=site,
        target_coords_NG_012232_1=f'{lo}-{hi}',
        target_coords_note=f'exon {exon} spans {a}-{b}; acceptor-frame {acc(lo)} to {acc(hi)}',
        source_document='FDA approved drug; sequence per product label / public literature',
        source_locator=approval,
        reported_skipping_efficiency='not applicable (clinically approved)',
        confidence='high',
        provenance_note=('sequence recalled from public sources and then VERIFIED '
                         'computationally: it is the exact reverse complement of a '
                         'unique contiguous window inside the stated DMD exon in '
                         'NG_012232.1, which would fail on any transcription error'),
    ))

# ---------- 2. UWA / Wilton patent US9758783 ----------
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'names.tsv')):
    line = line.strip()
    if not line:
        continue
    seqid, exon, name, table = line.split('\t')
    exon = int(exon)
    ex_n, frame, lo, hi, aso, sense = B.derive(seq, spans, name)
    assert ex_n == exon, f'{name}: exon mismatch'
    a, b = spans[exon - 1]
    if frame == 'A':
        site = 'acceptor side / exon 5\u2032 region' if lo < a else 'exon-internal'
    else:
        site = 'donor side / exon 3\u2032 junction'
    rows.append(dict(
        aso_id=f'US9758783_SEQID{seqid}',
        sequence_5to3=aso,
        length_nt=len(aso),
        chemistry="2'-O-methyl RNA, phosphorothioate backbone (as described in the patent)",
        target_exon=exon,
        oligo_name=name,
        annealing_site=site,
        target_coords_NG_012232_1=f'{lo}-{hi}',
        target_coords_note=(f'exon {exon} spans {a}-{b}; '
                            f'{"spans intron/exon boundary" if lo < a or hi > b else "wholly exonic"}'),
        source_document='US9758783B2, "Antisense molecules and methods for treating pathologies", Univ. of Western Australia (Wilton, Fletcher, Adams, Meloni); priority 2009-11-12',
        source_locator=f'SEQ ID NO: {seqid}, Table {table}',
        reported_skipping_efficiency='not stated in extracted text',
        confidence='high' if table == '1A' else 'high (table assignment 1A vs 1B not independently confirmed)',
        provenance_note=('sequence DERIVED from NG_012232.1 using the oligo name\u2019s exon '
                         'and annealing coordinates, not transcribed from the patent. '
                         'Derivation rules verified to exact character match against the '
                         'sequences printed in US9758783 for H5A(+35+65), H12A(+52+75), '
                         'H17A(-07+23), H58D(+17-07), H66D(+13-17), H4D(+14-11) and '
                         'H68D(+23-03).'),
    ))

out = sys.argv[1]
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, delimiter='\t')
    w.writeheader()
    w.writerows(rows)
print(f'wrote {len(rows)} rows to {out}')

# sanity report
import collections
print('by exon:', dict(sorted(collections.Counter(r['target_exon'] for r in rows).items())))
dupes = [s for s, n in collections.Counter(r['sequence_5to3'] for r in rows).items() if n > 1]
print('duplicate sequences:', dupes or 'none')
