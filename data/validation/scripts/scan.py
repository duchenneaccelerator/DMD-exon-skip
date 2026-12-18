#!/usr/bin/env python3
"""OligoWalk accessibility scan across DMD exons that carry known ASOs.

For each exon: fold exon +/- FLANK nt of flanking intron, walk a fixed-length
oligo across every position, and record the energy terms. Results are cached
per exon so the job can be resumed.
"""
import os, sys, csv, subprocess, re

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_table as B

FLANK = 50
OLIGO_LEN = 25
RNAS = '/tmp/rnastruct'
OUT = '/tmp/work/scans'
os.makedirs(OUT, exist_ok=True)

env = dict(os.environ, DATAPATH=f'{RNAS}/share/rnastructure/data_tables')


def exon_context(seq, spans, exon):
    a, b = spans[exon - 1]
    lo = a - FLANK
    hi = b + FLANK
    return seq[lo - 1:hi], lo, hi, a, b


def scan(seq, spans, exon):
    done = f'{OUT}/exon{exon}.tsv'
    if os.path.exists(done) and os.path.getsize(done) > 0:
        return 'cached'
    ctx, lo, hi, a, b = exon_context(seq, spans, exon)
    sf = f'{OUT}/exon{exon}.seq'
    rf = f'{OUT}/exon{exon}.rep'
    open(sf, 'w').write(f';\nexon{exon}\n{ctx}1')
    r = subprocess.run([f'{RNAS}/bin/OligoWalk', sf, rf, '-l', str(OLIGO_LEN),
                        '-m', '2', '-s', '0'],
                       env=env, capture_output=True, text=True)
    if r.returncode != 0:
        return f'FAILED rc={r.returncode}'
    rows = []
    started = False
    for line in open(rf):
        if line.startswith('Pos.'):
            started = True
            continue
        if not started:
            continue
        p = line.rstrip('\n').split('\t')
        p = [x for x in p if x != '']
        if len(p) < 7:
            continue
        pos = int(p[0])
        rows.append(dict(
            exon=exon, pos_in_ctx=pos,
            genomic_start=lo + pos - 1,
            genomic_end=lo + pos - 1 + OLIGO_LEN - 1,
            oligo=p[1], overall=float(p[2]), duplex=float(p[3]),
            tm=float(p[4]), break_target=float(p[5]),
            intra_oligo=float(p[6]), inter_oligo=float(p[7]),
        ))
    with open(done, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    return f'ok {len(rows)} windows'


if __name__ == '__main__':
    seq, spans = B.load()
    for exon in [int(x) for x in sys.argv[1:]]:
        print(exon, scan(seq, spans, exon), flush=True)
