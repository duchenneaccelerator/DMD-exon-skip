#!/usr/bin/env python3
"""Derive DMD exon-skipping ASO sequences from the reference gene.

Inputs : NG_012232.1 GenBank flatfile (DMD RefSeqGene, gene-sense orientation)
Method : UWA/Wilton oligo names encode exon + annealing coordinates.
         H<exon>A(start end) -> acceptor frame: +1 = first nt of exon,
                                                -1 = last nt of upstream intron
         H<exon>D(+X -Y)     -> donor frame:    X exonic nt counted back from the
                                                exon 3' end, plus Y intronic nt
                                                into the downstream intron.
                                                (Empirically fitted and verified
                                                against the sequences printed in
                                                US9758783 for H58D and H66D.)
         ASO = reverse complement of the targeted sense region, as RNA.
"""
import re, sys, csv

GB = '/tmp/pat/NG_012232.gb'

def load():
    gb = open(GB).read()
    feats = re.findall(r'^     exon            (complement\()?([\d\.<>]+)\)?$', gb, re.M)
    spans = [tuple(int(x) for x in loc.replace('<','').replace('>','').split('..'))
             for _c, loc in feats]
    seq = ''.join(re.findall(r'[acgtn]+', gb.split('ORIGIN')[1])).upper()
    assert len(spans) == 79, f'expected 79 exons, got {len(spans)}'
    return seq, spans

COMP = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(COMP)[::-1]

def region(spans, exon, frame, start, end):
    """Return 1-based inclusive genomic [lo, hi] for a named annealing site."""
    a, b = spans[exon - 1]
    if frame == 'A':
        def conv(n):
            return a + n - 1 if n > 0 else a + n      # no zero position
        lo, hi = conv(start), conv(end)
    else:
        # name is (+X -Y): X exonic nt back from the exon 3' end, Y intronic nt
        x, y = abs(start), abs(end)
        lo, hi = b - x + 1, b + y
    if lo > hi:
        lo, hi = hi, lo
    return lo, hi

NAME_RE = re.compile(r'^H(\d+)([AD])\(\s*([+-]\d+)\s*([+-]\d+)\s*\)$')

def derive(seq, spans, name):
    m = NAME_RE.match(name.replace('\u2212', '-').replace('\u2013', '-').replace(' ', ''))
    if not m:
        raise ValueError(f'unparsable name: {name}')
    exon, frame, s, e = int(m.group(1)), m.group(2), int(m.group(3)), int(m.group(4))
    lo, hi = region(spans, exon, frame, s, e)
    sense = seq[lo - 1:hi]
    return exon, frame, lo, hi, rc(sense).replace('T', 'U'), sense

if __name__ == '__main__':
    seq, spans = load()
    for name in sys.argv[1:]:
        exon, frame, lo, hi, aso, sense = derive(seq, spans, name)
        print(f'{name}\texon{exon}\tNG_012232.1:{lo}-{hi}\tlen={len(aso)}\t{aso}')
