"""Download the MFASS single-nucleotide-variant table and slim it for analysis.

MFASS (Cheung R, Insigne KD, Yao D, et al., *Mol Cell* 2019;73:183-194,
PMID 30503770) is a multiplexed functional assay of splicing using Sort-seq.
27,733 exonic and intronic single-nucleotide variants drawn from ExAC were
placed, each in its own 170 nt three-exon minigene construct, into HEK293T
cells and sorted on a splicing reporter. The readout is an **exon inclusion
index** per construct and a **delta inclusion index** against that exon's own
natural control.

Two public routes exist and they are not the same thing:

* **GEO GSE120695** holds the per-bin read counts only. Turning those into an
  inclusion index means reimplementing the authors' normalisation.
* The authors' own repository holds the processed table they tell readers to
  use, ``processed_data/snv/snv_data_clean.txt``. That is what this script
  fetches, from ``raw.githubusercontent.com``.

The repository carries **no licence file**. The data are public and the paper
is the thing to cite; we keep only a derived slim table and gitignore it, in
line with how the eSkip-Finder export is handled.
"""

from __future__ import annotations

import argparse
import csv
import sys
import urllib.request
from pathlib import Path

# Not pinned to a commit: this session had no GitHub API access to that
# repository and could not resolve a SHA, so the URL tracks master. The file
# has not changed since April 2019. If a rerun ever disagrees with the numbers
# in docs/mfass.md, that is the first thing to check.
MFASS_URL = (
    "https://raw.githubusercontent.com/KosuriLab/MFASS/"
    "master/processed_data/snv/snv_data_clean.txt"
)

KEEP = (
    "id",
    "ensembl_id",
    "sub_id",
    "chr",
    "start",
    "end",
    "strand",
    "intron1_len",
    "exon_len",
    "intron2_len",
    "ref_allele",
    "alt_allele",
    "rel_position",
    "category",
    "sequence",
    "nat_seq",
    "v2_index",
    "nat_v2_index",
    "v2_dpsi",
    "strong_lof",
)


def download(destination: Path) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    print(f"fetching {MFASS_URL} ...", file=sys.stderr)
    urllib.request.urlretrieve(MFASS_URL, destination)
    return destination


def slim(source: Path, destination: Path) -> int:
    with source.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [column for column in KEEP if column not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"{source}: missing columns {missing}")
        destination.parent.mkdir(parents=True, exist_ok=True)
        written = 0
        with destination.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=KEEP, delimiter="\t")
            writer.writeheader()
            for row in reader:
                writer.writerow({column: row[column] for column in KEEP})
                written += 1
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw", type=Path, default=Path("data/mfass/snv_data_clean.txt")
    )
    parser.add_argument("--out", type=Path, default=Path("data/mfass/mfass_snv.tsv"))
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="use an already downloaded --raw file",
    )
    args = parser.parse_args()

    if not args.skip_download or not args.raw.exists():
        download(args.raw)
    rows = slim(args.raw, args.out)
    print(f"wrote {args.out} ({rows} rows)")


if __name__ == "__main__":
    main()
