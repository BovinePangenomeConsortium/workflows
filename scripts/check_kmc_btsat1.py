#!/usr/bin/env python3
"""Query a KMC k-mer dump (.kmc.txt) for central-offset BTSAT1 diagnostic alleles.

Because KMC stores canonical k-mers, selecting a single deterministic motif
offset pair `(off_fwd, off_rc)` where `off_rc = k_len - off_fwd - motif_len`
ensures each assembled BTSAT1 monomer copy maps to at most one canonical
k-mer in `.kmc.txt`, avoiding ~120x double-counting across sliding windows.
Implemented using only the Python 3.14+ standard library.
"""

import sys

if sys.version_info < (3, 14):
    raise SystemExit(
        f"Python 3.14+ is required (found {sys.version_info.major}.{sys.version_info.minor})."
    )

import argparse
import csv
import io
from compression import gzip, zstd
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType

_RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_RC_TRANS)[::-1]


_MOTIFS: tuple[tuple[str, str], ...] = (
    ("6A_T", "GGAAAAAACCCCAGGTTCCAAATACAG"),
    ("7A_G", "GGAAAAAAACCCCAGGTTCCAAAGACAG"),
    ("6A_G", "GGAAAAAACCCCAGGTTCCAAAGACAG"),
    ("7A_T", "GGAAAAAAACCCCAGGTTCCAAATACAG"),
)
_CORE_FWD = "CCCCAGGTTCCAAA"
_CORE_REV = revcomp(_CORE_FWD)


@dataclass(slots=True)
class MotifStats:
    n_distinct: int = 0
    total_count: int = 0
    max_count: int = 0


def open_text(path: Path, *, newline: str | None = None) -> io.TextIOBase:
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)
    if magic == b"\x28\xb5\x2f\xfd":
        return zstd.open(path, "rt", encoding="utf-8", newline=newline)
    return path.open("rt", encoding="utf-8", newline=newline)


def check_kmc(kmc_path: Path, sample: str, output_path: Path) -> None:
    stats: dict[str, MotifStats] = {name: MotifStats() for name, _ in _MOTIFS}
    rc_motifs = MappingProxyType(
        {name: (seq, revcomp(seq), len(seq)) for name, seq in _MOTIFS}
    )

    with open_text(kmc_path) as fin:
        for line in fin:
            if _CORE_FWD not in line and _CORE_REV not in line:
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            kmer = parts[0].upper()
            count = int(parts[1])
            k_len = len(kmer)

            for name, (mf, mr, m_len) in rc_motifs.items():
                if k_len < m_len:
                    continue
                off_fwd = (k_len - m_len) // 2
                off_rc = k_len - off_fwd - m_len
                if (
                    kmer[off_fwd : off_fwd + m_len] == mf
                    or kmer[off_rc : off_rc + m_len] == mr
                ):
                    st = stats[name]
                    st.n_distinct += 1
                    st.total_count += count
                    if count > st.max_count:
                        st.max_count = count
                    break

    tot_6at = stats["6A_T"].total_count
    tot_7ag = stats["7A_G"].total_count
    max_6at = stats["6A_T"].max_count
    max_7ag = stats["7A_G"].max_count

    frac_total = (
        f"{tot_7ag / (tot_6at + tot_7ag):.6f}" if (tot_6at + tot_7ag) > 0 else "NA"
    )
    frac_max = (
        f"{max_7ag / (max_6at + max_7ag):.6f}" if (max_6at + max_7ag) > 0 else "NA"
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(
            [
                "sample",
                "state",
                "n_distinct_kmers",
                "total_kmer_count",
                "max_kmer_count",
                "frac_7A_G_by_total",
                "frac_7A_G_by_max",
            ]
        )
        for name, _ in _MOTIFS:
            st = stats[name]
            writer.writerow(
                [
                    sample,
                    name,
                    str(st.n_distinct),
                    str(st.total_count),
                    str(st.max_count),
                    frac_total,
                    frac_max,
                ]
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kmc", type=Path, required=True, help="Input KMC dump .kmc.txt")
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--output", type=Path, required=True, help="Output TSV file")
    args = parser.parse_args()
    check_kmc(args.kmc, args.sample, args.output)


if __name__ == "__main__":
    main()
