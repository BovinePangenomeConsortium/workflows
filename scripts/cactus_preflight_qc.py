#!/usr/bin/env python3
"""Pre-flight QC checks for a Minigraph-Cactus seqfile before submitting Toil jobs.

Checks each assembly (preferring <fasta>.fai when available, otherwise streaming FASTA):
  1. Missing files, empty assemblies, and duplicate event names.
  2. Header ':start-end' span consistency: (end - start + 1) == sequence length.
  3. Duplicate assemblies across distinct events (same realpath or identical contig-length digest).
  4. Reference presence, --ref-contigs coverage, and absence of ':start-end' suffixes on reference contigs.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import re
import sys
from pathlib import Path
from typing import TextIO
from urllib.parse import unquote, urlparse

RANGE_RE = re.compile(r"^(?P<base>.+):(?P<start>\d+)-(?P<end>\d+)$")
MINIGRAPH_EVENT = "_MINIGRAPH_"


def _resolve_path(raw: str) -> Path:
    if raw.startswith("file://"):
        parsed = urlparse(raw)
        return Path(unquote(parsed.path))
    return Path(raw)


def _open_fasta(path: Path) -> TextIO:
    with path.open("rb") as probe:
        is_gz = probe.read(2) == b"\x1f\x8b"
    if is_gz:
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _read_fai(fai_path: Path) -> list[tuple[str, int]]:
    records: list[tuple[str, int]] = []
    with fai_path.open("r", encoding="utf-8", errors="replace") as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                raise ValueError(f"Malformed .fai line in {fai_path}: {line!r}")
            records.append((parts[0].strip(), int(parts[1])))
    return records


def _read_fasta_records(fa_path: Path) -> list[tuple[str, int]]:
    records: list[tuple[str, int]] = []
    cur_name: str | None = None
    cur_len = 0
    with _open_fasta(fa_path) as fin:
        for raw_line in fin:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_name is not None:
                    records.append((cur_name, cur_len))
                cur_name = line[1:].split(None, 1)[0]
                cur_len = 0
            elif cur_name is not None:
                cur_len += len(line)
    if cur_name is not None:
        records.append((cur_name, cur_len))
    return records


def parse_seqfile(seqfile: Path) -> list[tuple[str, str]]:
    entries: list[tuple[str, str]] = []
    with seqfile.open("r", encoding="utf-8") as fin:
        for line in fin:
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or stripped.startswith("("):
                continue
            parts = stripped.split()
            if len(parts) < 2:
                continue
            event = parts[0].lstrip("*")
            if event == MINIGRAPH_EVENT:
                continue
            entries.append((event, parts[1]))
    return entries


def _norm_event_name(name: str) -> str:
    return name if "#" in name else f"{name}#0"


def _contig_leaf(name: str) -> str:
    return name.rsplit("#", 1)[-1]


def _length_digest(lengths: list[int]) -> str:
    h = hashlib.sha256()
    for val in sorted(lengths):
        h.update(f"{val}\n".encode("ascii"))
    return h.hexdigest()


def run_preflight(
    seqfile: Path,
    references: list[str] | None = None,
    ref_contigs: list[str] | None = None,
    out_tsv: Path | None = None,
    allow_duplicate_assemblies: bool = False,
) -> tuple[bool, list[str], list[dict[str, object]]]:
    errors: list[str] = []
    rows: list[dict[str, object]] = []

    if not seqfile.is_file():
        return False, [f"Seqfile not found: {seqfile}"], rows

    entries = parse_seqfile(seqfile)
    if not entries:
        return False, [f"Seqfile contains no assembly entries: {seqfile}"], rows

    seen_events: set[str] = set()
    seen_realpaths: dict[str, str] = {}
    seen_digests: dict[tuple[int, int, str], str] = {}
    ref_contig_set = set(ref_contigs or [])
    expected_ref = references[0] if references else None

    for idx, (event, raw_path) in enumerate(entries):
        notes: list[str] = []
        status = "OK"
        fa_path = _resolve_path(raw_path)
        if not fa_path.is_absolute():
            cand = seqfile.parent / fa_path
            if cand.exists():
                fa_path = cand

        if event in seen_events:
            errors.append(f"Duplicate event name in seqfile: {event}")
            notes.append("duplicate_event")
            status = "FAIL"
        seen_events.add(event)

        if idx == 0 and expected_ref:
            if event != expected_ref and _norm_event_name(event) != _norm_event_name(expected_ref):
                errors.append(
                    f"First seqfile event {event!r} does not match primary --reference {expected_ref!r}"
                )
                notes.append("reference_mismatch")
                status = "FAIL"

        if not fa_path.is_file():
            errors.append(f"Missing FASTA for {event}: {fa_path}")
            rows.append({
                "event": event,
                "fasta": str(fa_path),
                "source": "missing",
                "n_contigs": 0,
                "total_bp": 0,
                "span_mismatches": 0,
                "status": "FAIL",
                "notes": ";".join(notes + ["missing_file"]),
            })
            continue

        real_str = os.path.realpath(fa_path)
        if real_str in seen_realpaths:
            prev = seen_realpaths[real_str]
            msg = f"Duplicate FASTA realpath for {event} and {prev}: {real_str}"
            if allow_duplicate_assemblies:
                notes.append(f"dup_path_warn:{prev}")
            else:
                errors.append(msg)
                notes.append(f"dup_path:{prev}")
                status = "FAIL"
        else:
            seen_realpaths[real_str] = event

        fai_path = Path(f"{fa_path}.fai")
        if fai_path.is_file():
            try:
                records = _read_fai(fai_path)
                source = "fai"
            except Exception as exc:
                errors.append(f"Failed reading {fai_path} for {event}: {exc}")
                rows.append({
                    "event": event,
                    "fasta": str(fa_path),
                    "source": "fai_error",
                    "n_contigs": 0,
                    "total_bp": 0,
                    "span_mismatches": 0,
                    "status": "FAIL",
                    "notes": ";".join(notes + ["bad_fai"]),
                })
                continue
        else:
            try:
                records = _read_fasta_records(fa_path)
                source = "fasta"
            except Exception as exc:
                errors.append(f"Failed reading FASTA {fa_path} for {event}: {exc}")
                rows.append({
                    "event": event,
                    "fasta": str(fa_path),
                    "source": "fasta_error",
                    "n_contigs": 0,
                    "total_bp": 0,
                    "span_mismatches": 0,
                    "status": "FAIL",
                    "notes": ";".join(notes + ["bad_fasta"]),
                })
                continue

        if not records:
            errors.append(f"Empty assembly (0 contigs) for {event}: {fa_path}")
            notes.append("empty_assembly")
            status = "FAIL"

        lengths = [ln for _, ln in records]
        total_bp = sum(lengths)
        span_bad: list[str] = []
        ref_range_hits: list[str] = []
        ref_leaves: set[str] = set()

        for name, seq_len in records:
            leaf = _contig_leaf(name)
            m = RANGE_RE.match(name)
            if m:
                start = int(m.group("start"))
                end = int(m.group("end"))
                if start < 1 or end < start or (end - start + 1) != seq_len:
                    span_bad.append(f"{name} (header_span={end - start + 1}, seq_len={seq_len})")
                base_leaf = _contig_leaf(m.group("base"))
                if idx == 0 and ref_contig_set and base_leaf in ref_contig_set:
                    ref_range_hits.append(name)
            if idx == 0:
                ref_leaves.add(leaf)

        if span_bad:
            sample = ", ".join(span_bad[:5])
            more = f" (+{len(span_bad) - 5} more)" if len(span_bad) > 5 else ""
            errors.append(
                f"Header :start-end span mismatch in {event} ({len(span_bad)} contigs): {sample}{more}"
            )
            notes.append(f"span_mismatch:{len(span_bad)}")
            status = "FAIL"

        if idx == 0 and ref_range_hits:
            sample = ", ".join(ref_range_hits[:5])
            more = f" (+{len(ref_range_hits) - 5} more)" if len(ref_range_hits) > 5 else ""
            errors.append(
                f"Reference {event} has ':start-end' suffix on --ref-contigs entries ({len(ref_range_hits)}): {sample}{more}"
            )
            notes.append(f"ref_range_suffix:{len(ref_range_hits)}")
            status = "FAIL"

        if idx == 0 and ref_contig_set:
            missing_ref = [c for c in (ref_contigs or []) if c not in ref_leaves]
            if missing_ref:
                errors.append(
                    f"Reference {event} is missing --ref-contigs entries: {', '.join(missing_ref)}"
                )
                notes.append(f"missing_ref_contigs:{len(missing_ref)}")
                status = "FAIL"

        digest_key = (len(lengths), total_bp, _length_digest(lengths))
        if digest_key in seen_digests:
            prev = seen_digests[digest_key]
            msg = (
                f"Duplicate assembly content signature between {event} and {prev} "
                f"(n_contigs={len(lengths)}, total_bp={total_bp})"
            )
            if allow_duplicate_assemblies:
                notes.append(f"dup_content_warn:{prev}")
            else:
                errors.append(msg)
                notes.append(f"dup_content:{prev}")
                status = "FAIL"
        else:
            seen_digests[digest_key] = event

        rows.append({
            "event": event,
            "fasta": str(fa_path),
            "source": source,
            "n_contigs": len(lengths),
            "total_bp": total_bp,
            "span_mismatches": len(span_bad),
            "status": status,
            "notes": ";".join(notes),
        })

    if out_tsv is not None:
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        cols = ("event", "fasta", "source", "n_contigs", "total_bp", "span_mismatches", "status", "notes")
        lines = ["\t".join(cols)]
        for r in rows:
            lines.append("\t".join(str(r[c]) for c in cols))
        out_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return len(errors) == 0, errors, rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Pre-flight QC checks for a Minigraph-Cactus seqfile.")
    parser.add_argument("seqfile", type=Path, help="Input Cactus seqfile.tsv")
    parser.add_argument("--reference", nargs="+", default=None, help="Expected reference event name(s)")
    parser.add_argument("--ref-contigs", nargs="*", default=None, help="Required reference contig names")
    parser.add_argument("--out", type=Path, default=None, help="Optional path for TSV summary report")
    parser.add_argument(
        "--allow-duplicate-assemblies",
        action="store_true",
        help="Warn instead of failing when two distinct events share the same FASTA path or contig-length digest",
    )
    args = parser.parse_args(argv)
    ok, errors, rows = run_preflight(
        args.seqfile,
        references=args.reference,
        ref_contigs=args.ref_contigs,
        out_tsv=args.out,
        allow_duplicate_assemblies=args.allow_duplicate_assemblies,
    )
    if not ok:
        for err in errors:
            sys.stderr.write(f"PREFLIGHT ERROR: {err}\n")
        return 1
    sys.stderr.write(f"PREFLIGHT OK: checked {len(rows)} assemblies from {args.seqfile}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
