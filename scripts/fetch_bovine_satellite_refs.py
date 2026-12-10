#!/usr/bin/env python3
"""Prepare the curated Bovinae satellite DNA reference FASTA from NCBI GenBank.

Uses an optional local `--seed-fasta` when available and fetches any missing
accessions in a single batched NCBI Entrez `efetch` request, writing canonical
80-column wrapped FASTA records atomically so interrupted downloads never leave
truncated outputs. Implemented using only the Python 3.15+ standard library.
"""

import sys

if sys.version_info < (3, 15):
    raise SystemExit(
        f"Python 3.15+ is required (found {sys.version_info.major}.{sys.version_info.minor})."
    )

import argparse
import os
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
_VALID_BASES: frozenset[str] = frozenset("ACGTNRYSWKMBDHV")


@dataclass(frozen=True, slots=True)
class RefSpec:
    accession: str
    short_name: str
    species: str
    catalog_fallback: bool
    description: str


_MANIFEST: tuple[RefSpec, ...] = (
    RefSpec(
        "V00124.1",
        "SAT1.715_SATI_6AT",
        "Bos_taurus",
        True,
        "Bovine 1.715 satellite I (RepeatMasker BTSAT4, 6A+T)",
    ),
    RefSpec(
        "J00036.1",
        "SAT1.715_SATI_7AG",
        "Bos_taurus",
        False,
        "Bovine 1.715 satellite I (7A+G)",
    ),
    RefSpec(
        "V00125.1",
        "SAT1.715_SATI_consensus",
        "Bos_taurus",
        False,
        "Bovine 1.715 satellite I 1399bp consensus",
    ),
    RefSpec(
        "KF787959.1",
        "Bison_SATI_1406",
        "Bison_bonasus",
        False,
        "Bison bonasus satellite I 1406bp",
    ),
    RefSpec(
        "J00026.1",
        "SAT1.706_SATIII_segB",
        "Bos_taurus",
        False,
        "Bovine 1.706 satellite III segment B",
    ),
    RefSpec(
        "J00028.1",
        "SAT1.706_SATIII_segD",
        "Bos_taurus",
        False,
        "Bovine 1.706 satellite III segment D",
    ),
    RefSpec(
        "V00127.1",
        "SAT1.706_SATIII_46bp",
        "Bos_taurus",
        False,
        "Bovine 1.706/SATIII 46bp repeat unit",
    ),
    RefSpec(
        "V00128.1",
        "SAT1.706_SATIII_114bp",
        "Bos_taurus",
        False,
        "Bovine 1.706/SATIII 114bp fragment",
    ),
    RefSpec(
        "V00132.1",
        "SAT1.706_SATIII_136bp",
        "Bos_taurus",
        False,
        "Bovine 1.706/SATIII 136bp fragment",
    ),
    RefSpec(
        "V00115.1",
        "SAT1.711a",
        "Bos_taurus",
        True,
        "Bovine 1.711a satellite DNA with INS-1.711A",
    ),
    RefSpec(
        "V00116.1",
        "INS1.711B",
        "Bos_taurus",
        False,
        "Bovine 1.711b insertion-like element INS-1.711B",
    ),
    RefSpec(
        "AF162499.1",
        "SAT1.711b_taurus",
        "Bos_taurus",
        False,
        "Bos taurus satellite 1.711b partial",
    ),
    RefSpec(
        "AF162500.1",
        "SAT1.711b_indicus",
        "Bos_indicus",
        False,
        "Bos indicus satellite 1.711b partial",
    ),
    RefSpec(
        "K00133.1",
        "SAT1.711b_fragF",
        "Bos_taurus",
        False,
        "Bovine 1.711b satellite F fragment",
    ),
    RefSpec(
        "X00979.1",
        "SAT1.709_SATIV",
        "Bos_taurus",
        True,
        "Bovine 1.709 satellite IV",
    ),
    RefSpec(
        "X03116.1",
        "SAT1.723_SATII_686",
        "Bos_taurus",
        True,
        "Bovine 1.723 satellite II 686bp repeat",
    ),
    RefSpec(
        "M36668.1",
        "SAT1.723_SATII_680",
        "Bos_taurus",
        False,
        "Bovine 1.723 satellite II 680bp repeat",
    ),
    RefSpec(
        "M26067.1",
        "SAT_btDYZ1_Y",
        "Bos_taurus",
        True,
        "Bovine Y-centromeric satellite btDYZ-1",
    ),
    RefSpec(
        "AY303974.1",
        "SAT_BC1.2_Y",
        "Bos_taurus",
        False,
        "Bovine Y-specific repeat BC1.2",
    ),
    RefSpec(
        "AJ884576.1",
        "SAT_chrX_centr",
        "Bos_taurus",
        True,
        "Bos taurus chromosome X centromeric-specific satellite",
    ),
    RefSpec(
        "AB012926.1",
        "Bbub_SATI",
        "Bubalus_bubalis",
        True,
        "Bubalus bubalis satellite I 1.4kb",
    ),
    RefSpec(
        "AB012929.1",
        "Bbub_SATII_0.7kb",
        "Bubalus_bubalis",
        True,
        "Bubalus bubalis satellite II 0.7kb",
    ),
    RefSpec(
        "AY940196.1",
        "Bbub_PHSR1.3",
        "Bubalus_bubalis",
        False,
        "Bubalus bubalis clone PHSR1.3 satellite",
    ),
    RefSpec(
        "AY873795.1",
        "Bbub_pHR652",
        "Bubalus_bubalis",
        False,
        "Bubalus bubalis clone pHR.652 satellite",
    ),
    RefSpec(
        "DQ020282.1",
        "Bbub_pHR2",
        "Bubalus_bubalis",
        False,
        "Bubalus bubalis clone pHR2 satellite",
    ),
    RefSpec(
        "DQ131586.1",
        "Bbub_pDR339",
        "Bubalus_bubalis",
        False,
        "Bubalus bubalis clone pDR.339 satellite",
    ),
    RefSpec(
        "AF129407.1",
        "Bgaur_SAT",
        "Bos_gaurus",
        False,
        "Bos gaurus satellite DNA",
    ),
)


def _index_fasta_text(text: str) -> dict[str, str]:
    """Parse FASTA text and index sequences by accession and unversioned prefix."""
    records: dict[str, str] = {}
    hdr: str | None = None
    chunks: list[str] = []

    def _store(header: str, seq_chunks: list[str]) -> None:
        seq = "".join(seq_chunks).upper()
        if not seq:
            return
        token = header[1:].split()[0]
        parts = token.split("|")
        # Support both `short|ACC|...` and GenBank `>ACC ...`
        candidates = [parts[1], parts[0]] if len(parts) > 1 and parts[1] else [parts[0]]
        for cand in candidates:
            records.setdefault(cand, seq)
            base = cand.split(".", 1)[0]
            if base:
                records.setdefault(base, seq)

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                _store(hdr, chunks)
            hdr = line
            chunks = []
        else:
            chunks.append(line)
    if hdr is not None:
        _store(hdr, chunks)
    return records


def _lookup_sequence(records: dict[str, str], accession: str) -> str | None:
    return records.get(accession) or records.get(accession.split(".", 1)[0])


def fetch_ncbi_fasta(
    accessions: list[str], *, retries: int = 3, timeout: float = 30.0
) -> dict[str, str]:
    """Fetch nucleotide FASTA records from NCBI Entrez efetch in one batched request."""
    if not accessions:
        return {}
    params: dict[str, str] = {
        "db": "nuccore",
        "id": ",".join(accessions),
        "rettype": "fasta",
        "retmode": "text",
        "tool": "BPC_workflows",
    }
    if api_key := os.environ.get("NCBI_API_KEY"):
        params["api_key"] = api_key
    url = f"{_EFETCH_URL}?{urllib.parse.urlencode(params)}"

    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "BPC_workflows/1.0"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                body = resp.read().decode("utf-8")
            parsed = _index_fasta_text(body)
            if parsed:
                return parsed
            raise RuntimeError("NCBI efetch returned an empty FASTA payload.")
        except (urllib.error.URLError, TimeoutError, RuntimeError) as err:
            last_err = err
            if attempt + 1 < retries:
                time.sleep(2**attempt)
    raise SystemExit(
        f"Failed to fetch NCBI satellite sequences after {retries} attempts: {last_err}"
    )


def build_refs_fasta(
    output: Path,
    seed_fasta: Path | None = None,
    *,
    retries: int = 3,
    timeout: float = 30.0,
) -> None:
    """Resolve all manifest accessions from seed and/or NCBI and write output atomically."""
    seed_records: dict[str, str] = {}
    if seed_fasta and seed_fasta.is_file():
        seed_records = _index_fasta_text(seed_fasta.read_text(encoding="utf-8"))

    resolved: dict[str, str] = {}
    missing: list[str] = []
    for spec in _MANIFEST:
        seq = _lookup_sequence(seed_records, spec.accession)
        if seq is not None:
            resolved[spec.accession] = seq
        else:
            missing.append(spec.accession)

    if missing:
        fetched = fetch_ncbi_fasta(missing, retries=retries, timeout=timeout)
        for acc in missing:
            seq = _lookup_sequence(fetched, acc)
            if seq is not None:
                resolved[acc] = seq

    still_missing = [spec.accession for spec in _MANIFEST if spec.accession not in resolved]
    if still_missing:
        raise SystemExit(
            "Missing required GenBank satellite accessions: " + ", ".join(still_missing)
        )

    lines: list[str] = []
    for spec in _MANIFEST:
        seq = resolved[spec.accession]
        invalid = set(seq) - _VALID_BASES
        if not seq or invalid:
            raise SystemExit(
                f"Invalid sequence for {spec.accession} (len={len(seq)}, invalid={sorted(invalid)})"
            )
        fallback_tag = " catalog_fallback=true" if spec.catalog_fallback else ""
        lines.append(
            f">{spec.short_name}|{spec.accession}|{spec.species}|{len(seq)}bp "
            f"{spec.description}{fallback_tag}"
        )
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80])

    output.parent.mkdir(parents=True, exist_ok=True)
    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=output.parent,
            prefix=f".{output.name}.",
            suffix=".tmp",
            delete=False,
        ) as fout:
            tmp_path = Path(fout.name)
            fout.write("\n".join(lines) + "\n")
        tmp_path.replace(output)
    except Exception:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Destination FASTA path for curated Bovinae satellite references",
    )
    parser.add_argument(
        "--seed-fasta",
        type=Path,
        default=None,
        help="Optional existing reference FASTA to reuse matching accessions before querying NCBI",
    )
    parser.add_argument(
        "--retries", type=int, default=3, help="Number of NCBI download retries (default: 3)"
    )
    parser.add_argument(
        "--timeout", type=float, default=30.0, help="HTTP request timeout in seconds (default: 30)"
    )
    args = parser.parse_args()
    build_refs_fasta(
        args.output,
        seed_fasta=args.seed_fasta,
        retries=args.retries,
        timeout=args.timeout,
    )


if __name__ == "__main__":
    main()
