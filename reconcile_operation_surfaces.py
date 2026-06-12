#!/usr/bin/env python3

"""Materialize and compare operation surfaces across spec, judge, and reference.

This script creates concrete inventories for:

- Canonical operation IDs from faster-blaster's judge header
- Concrete operation names from the appendix and direct superset parsing
- Public operations exported by faster-blaster-reference, limited to files the
  current build actually compiles via compile_commands.json

Outputs are written to build/op_reconciliation/ so the inventories and diffs
can be inspected directly.
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parent
FB_ROOT = ROOT.parent / "faster-blaster"
DEFAULT_SPEC = FB_ROOT / "FASTER-BLASTER-OPERATIONS-SUPERSET.md"
DEFAULT_APPENDIX = FB_ROOT / "FASTER-BLASTER-OPERATIONS-LIST-APPENDIX.md"
DEFAULT_JUDGE = FB_ROOT / "src" / "judge" / "judge_op_ids.h"
DEFAULT_OUT_DIR = ROOT / "build" / "op_reconciliation"

COMPILE_COMMAND_CANDIDATES = [
    ROOT / "compile_commands.json",
    ROOT / "build-clang-ninja" / "compile_commands.json",
    ROOT / "build-asan" / "compile_commands.json",
    ROOT / "build" / "compile_commands.json",
]

SPECIAL_UTILITY_NAMES = {
    "icmax1",
    "iladlc",
    "iladlr",
    "lsame",
    "xerbla",
}

STOPWORDS = {
    "a",
    "alpha",
    "api",
    "appendix",
    "architecture",
    "base",
    "batch",
    "beta",
    "blas",
    "build",
    "call",
    "category",
    "char",
    "code",
    "combined",
    "complete",
    "concrete",
    "const",
    "count",
    "data",
    "design",
    "diag",
    "document",
    "driver",
    "enum",
    "eventual",
    "example",
    "extends",
    "extension",
    "fact",
    "family",
    "float",
    "fortran",
    "function",
    "generic",
    "implementation",
    "include",
    "index",
    "info",
    "int",
    "interface",
    "job",
    "lapack",
    "level",
    "list",
    "matrix",
    "most",
    "name",
    "named",
    "naming",
    "norm",
    "notes",
    "null",
    "operation",
    "operations",
    "overview",
    "package",
    "pack",
    "parallel",
    "pointer",
    "precision",
    "problem",
    "real",
    "related",
    "returns",
    "routine",
    "routines",
    "same",
    "section",
    "slots",
    "solve",
    "sparse",
    "standard",
    "summary",
    "surface",
    "system",
    "tensor",
    "total",
    "trans",
    "type",
    "types",
    "unified",
    "update",
    "use",
    "uses",
    "variant",
    "variants",
    "vector",
    "void",
}


@dataclass(frozen=True)
class ExportRecord:
    raw_name: str
    normalized_name: str
    file_path: Path


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="ignore")


def write_lines(path: Path, lines: Iterable[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    ordered = list(lines)
    text = "\n".join(ordered)
    if ordered:
        text += "\n"
    path.write_text(text, encoding="utf-8")


def write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


def sorted_unique(values: Iterable[str]) -> list[str]:
    return sorted({value for value in values if value})


def looks_like_operation_name(name: str, known_names: set[str]) -> bool:
    token = name.strip().lower()
    if not token or token in STOPWORDS:
        return False
    if token.endswith("_"):
        base = token[:-1]
        if base in known_names:
            return True
        token = base
    if token in known_names or token in SPECIAL_UTILITY_NAMES:
        return True
    if token.startswith(("fb_", "cblas_", "mkl_")):
        return True
    if re.match(r"^p[sdcz][a-z0-9_]+$", token):
        return True
    if re.match(r"^[isdcz][a-z0-9_]{2,}$", token):
        return True
    return False


def normalize_for_compare(name: str, canonical_names: set[str]) -> str:
    token = name.strip().lower()
    if token.endswith("_"):
        token = token[:-1]
    if token.startswith("cblas_"):
        if token in canonical_names:
            return token
        candidate = token[6:]
        if candidate in canonical_names or candidate in SPECIAL_UTILITY_NAMES:
            return candidate
    return token


def resolve_known_name(name: str, known_names: set[str], canonical_names: set[str]) -> str | None:
    token = name.strip().lower()
    if not token:
        return None

    candidates = [token]
    if token.endswith("_"):
        candidates.append(token[:-1])
    if token.startswith("cblas_"):
        if token in known_names:
            return token
        candidates.append(token[6:])

    for candidate in candidates:
        normalized = normalize_for_compare(candidate, canonical_names)
        if candidate in known_names:
            return candidate
        if normalized in known_names:
            return normalized
    return None


def is_reference_surface_name(name: str, known_names: set[str], canonical_names: set[str]) -> bool:
    token = name.strip().lower()
    if not token:
        return False
    if token.startswith(("fb_", "mkl_")):
        return True
    if token.startswith("cblas_"):
        return resolve_known_name(token, known_names, canonical_names) is not None
    if re.match(r"^p[sdcz][a-z0-9_]+_?$", token):
        return resolve_known_name(token, known_names, canonical_names) is not None
    base = token[:-1] if token.endswith("_") else token
    return base in known_names or base in canonical_names


def extract_judge_canonical(judge_header: Path) -> tuple[list[tuple[int, str]], list[str]]:
    pattern = re.compile(r"^#define FB_OP_(?!_)([A-Z0-9_]+)\s+([0-9]+)$", re.MULTILINE)
    rows = [(int(op_id), name.lower()) for name, op_id in pattern.findall(read_text(judge_header))]
    rows.sort()
    names = [name for _, name in rows]
    return rows, names


def extract_appendix_ops(appendix_md: Path) -> list[str]:
    text = read_text(appendix_md)
    match = re.search(r"```text\s*(.*?)\s*```", text, re.DOTALL)
    if not match:
        raise RuntimeError(f"Could not find appendix text block in {appendix_md}")
    ops = [line.strip().lower() for line in match.group(1).splitlines() if line.strip()]
    return sorted_unique(ops)


def extract_direct_spec_tokens(spec_md: Path, known_names: set[str], canonical_names: set[str]) -> list[str]:
    text = read_text(spec_md)
    tokens: set[str] = set()

    for snippet in re.findall(r"`([^`]+)`", text):
        token = snippet.strip().lower()
        resolved = resolve_known_name(token, known_names, canonical_names)
        if resolved:
            tokens.add(resolved)

    for token in re.findall(r"^\s*\d+\.\s+([A-Za-z_][A-Za-z0-9_]*)\b", text, re.MULTILINE):
        lowered = token.lower()
        resolved = resolve_known_name(lowered, known_names, canonical_names)
        if resolved:
            tokens.add(resolved)

    for token in re.findall(r"^\s*[-*]\s+([A-Za-z_][A-Za-z0-9_]*)\b", text, re.MULTILINE):
        lowered = token.lower()
        resolved = resolve_known_name(lowered, known_names, canonical_names)
        if resolved:
            tokens.add(resolved)

    for block in re.findall(r"```(?:[a-zA-Z0-9_+-]*)\s*(.*?)```", text, re.DOTALL):
        for token in re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", block):
            lowered = token.lower()
            resolved = resolve_known_name(lowered, known_names, canonical_names)
            if resolved:
                tokens.add(resolved)

    return sorted(tokens)


def find_compile_commands(path_hint: Path | None) -> Path | None:
    if path_hint and path_hint.exists():
        return path_hint
    for candidate in COMPILE_COMMAND_CANDIDATES:
        if candidate.exists():
            return candidate
    return None


def load_compiled_source_files(repo_root: Path, compile_commands: Path | None) -> list[Path]:
    if compile_commands is None:
        return sorted(path for path in (repo_root / "src").rglob("*.c"))

    data = json.loads(read_text(compile_commands))
    files = set()
    for entry in data:
        file_path = Path(entry["file"])
        try:
            resolved = file_path.resolve()
        except FileNotFoundError:
            resolved = file_path
        if not resolved.suffix.lower() == ".c":
            continue
        try:
            relative = resolved.relative_to(repo_root)
        except ValueError:
            continue
        if relative.parts and relative.parts[0] == "src":
            files.add(resolved)
    return sorted(files)


def extract_exports_from_sources(
    source_files: Iterable[Path],
    repo_root: Path,
    known_names: set[str],
    canonical_names: set[str],
) -> list[ExportRecord]:
    pattern = re.compile(
        r"FBR_EXPORT\b(?:(?![;{}]).){0,300}?\b([A-Za-z_][A-Za-z0-9_]*)\s*\(",
        re.DOTALL,
    )
    records: list[ExportRecord] = []

    for file_path in source_files:
        text = read_text(file_path)
        relative = file_path.relative_to(repo_root)
        for raw_name in pattern.findall(text):
            lowered = raw_name.lower()
            if not is_reference_surface_name(lowered, known_names, canonical_names):
                continue
            records.append(
                ExportRecord(
                    raw_name=lowered,
                    normalized_name=normalize_for_compare(lowered, canonical_names),
                    file_path=relative,
                )
            )
    unique_records = {(record.raw_name, record.normalized_name, record.file_path): record for record in records}
    return sorted(unique_records.values(), key=lambda record: (record.normalized_name, record.raw_name, str(record.file_path)))


def build_markdown_summary(summary: dict[str, object]) -> str:
    counts = summary["counts"]
    diffs = summary["diffs"]
    compile_commands = summary.get("compile_commands") or "not found"

    lines = [
        "# Operation Surface Reconciliation",
        "",
        f"- Compile commands used: `{compile_commands}`",
        f"- Judge canonical ops: `{counts['judge_canonical']}`",
        f"- Appendix concrete ops: `{counts['appendix_concrete']}`",
        f"- Direct op-like tokens from superset: `{counts['spec_direct_tokens']}`",
        f"- Materialized spec concrete ops: `{counts['spec_materialized']}`",
        f"- Raw reference exports from compiled sources: `{counts['reference_raw_exports']}`",
        f"- Normalized reference ops: `{counts['reference_normalized_exports']}`",
        "",
        "## Key Diffs",
        "",
        f"- Judge canonical missing from materialized spec: `{diffs['judge_missing_from_materialized_spec']}`",
        f"- Materialized spec canonical extras not in judge: `{diffs['materialized_spec_canonical_extras']}`",
        f"- Judge canonical missing from reference: `{diffs['judge_missing_from_reference']}`",
        f"- Reference canonical extras not in judge: `{diffs['reference_canonical_extras']}`",
        f"- Materialized spec concrete names missing from reference: `{diffs['spec_concrete_missing_from_reference']}`",
        f"- Reference comparison names not in materialized spec: `{diffs['reference_concrete_extras']}`",
        "",
        "## Notes",
        "",
        "- `judge_op_ids.h` is treated as the canonical operation-ID surface, not as a one-row-per-export table.",
        "- The concrete spec surface is built from the appendix plus direct extraction from the main superset document.",
        "- The reference inventory is limited to source files present in `compile_commands.json`, so excluded or unbuilt source files do not inflate the count.",
        "- `cblas_*` BLAS exports and trailing-underscore LAPACK exports are normalized onto canonical names for judge/reference diffs.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    parser.add_argument("--appendix", type=Path, default=DEFAULT_APPENDIX)
    parser.add_argument("--judge", type=Path, default=DEFAULT_JUDGE)
    parser.add_argument("--reference-root", type=Path, default=ROOT)
    parser.add_argument("--compile-commands", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    judge_rows, judge_canonical = extract_judge_canonical(args.judge)
    judge_canonical_set = set(judge_canonical)

    appendix_ops = extract_appendix_ops(args.appendix)
    appendix_set = set(appendix_ops)

    known_names = judge_canonical_set | appendix_set | SPECIAL_UTILITY_NAMES
    direct_spec_tokens = extract_direct_spec_tokens(args.spec, known_names, judge_canonical_set)
    direct_spec_set = set(direct_spec_tokens)

    materialized_spec = sorted_unique(appendix_set | direct_spec_set)
    materialized_spec_set = set(materialized_spec)
    materialized_spec_canonical = sorted_unique(
        normalize_for_compare(name, judge_canonical_set) for name in materialized_spec
    )
    materialized_spec_canonical_set = set(materialized_spec_canonical)

    compile_commands = find_compile_commands(args.compile_commands)
    compiled_source_files = load_compiled_source_files(args.reference_root, compile_commands)
    export_records = extract_exports_from_sources(
        compiled_source_files,
        args.reference_root,
        known_names=materialized_spec_set | judge_canonical_set,
        canonical_names=judge_canonical_set,
    )

    raw_reference_exports = sorted_unique(record.raw_name for record in export_records)
    normalized_reference_exports = sorted_unique(record.normalized_name for record in export_records)
    raw_reference_export_set = set(raw_reference_exports)
    normalized_reference_export_set = set(normalized_reference_exports)

    reference_concrete_names = sorted_unique(
        set(normalized_reference_exports) | (raw_reference_export_set & materialized_spec_set)
    )
    reference_concrete_name_set = set(reference_concrete_names)

    judge_missing_from_materialized_spec = sorted(judge_canonical_set - materialized_spec_canonical_set)
    materialized_spec_canonical_extras = sorted(materialized_spec_canonical_set - judge_canonical_set)
    judge_missing_from_reference = sorted(judge_canonical_set - normalized_reference_export_set)
    reference_canonical_extras = sorted(normalized_reference_export_set - judge_canonical_set)
    spec_concrete_missing_from_reference = sorted(materialized_spec_set - reference_concrete_name_set)
    reference_concrete_extras = sorted(reference_concrete_name_set - materialized_spec_set)
    direct_spec_not_in_appendix = sorted(direct_spec_set - appendix_set)
    appendix_not_in_direct_spec = sorted(appendix_set - direct_spec_set)

    write_lines(out_dir / "judge_canonical_ops.tsv", [f"{op_id}\t{name}" for op_id, name in judge_rows])
    write_lines(out_dir / "appendix_concrete_ops.txt", appendix_ops)
    write_lines(out_dir / "spec_direct_tokens.txt", direct_spec_tokens)
    write_lines(out_dir / "spec_direct_tokens_not_in_appendix.txt", direct_spec_not_in_appendix)
    write_lines(out_dir / "appendix_tokens_not_seen_directly_in_spec.txt", appendix_not_in_direct_spec)
    write_lines(out_dir / "spec_materialized_ops.txt", materialized_spec)
    write_lines(out_dir / "spec_materialized_canonical_ops.txt", materialized_spec_canonical)
    write_lines(out_dir / "compiled_source_files.txt", [str(path.relative_to(args.reference_root)) for path in compiled_source_files])
    write_lines(out_dir / "reference_export_raw_ops.txt", raw_reference_exports)
    write_lines(out_dir / "reference_export_normalized_ops.txt", normalized_reference_exports)
    write_lines(
        out_dir / "reference_export_map.tsv",
        [f"{record.raw_name}\t{record.normalized_name}\t{record.file_path.as_posix()}" for record in export_records],
    )
    write_lines(out_dir / "judge_missing_from_materialized_spec.txt", judge_missing_from_materialized_spec)
    write_lines(out_dir / "materialized_spec_canonical_extras.txt", materialized_spec_canonical_extras)
    write_lines(out_dir / "judge_missing_from_reference.txt", judge_missing_from_reference)
    write_lines(out_dir / "reference_canonical_extras.txt", reference_canonical_extras)
    write_lines(out_dir / "spec_concrete_missing_from_reference.txt", spec_concrete_missing_from_reference)
    write_lines(out_dir / "reference_concrete_extras.txt", reference_concrete_extras)

    summary = {
        "compile_commands": str(compile_commands) if compile_commands else None,
        "counts": {
            "judge_canonical": len(judge_canonical),
            "appendix_concrete": len(appendix_ops),
            "spec_direct_tokens": len(direct_spec_tokens),
            "spec_materialized": len(materialized_spec),
            "spec_materialized_canonical": len(materialized_spec_canonical),
            "compiled_source_files": len(compiled_source_files),
            "reference_raw_exports": len(raw_reference_exports),
            "reference_normalized_exports": len(normalized_reference_exports),
            "reference_concrete_names": len(reference_concrete_names),
        },
        "diffs": {
            "judge_missing_from_materialized_spec": len(judge_missing_from_materialized_spec),
            "materialized_spec_canonical_extras": len(materialized_spec_canonical_extras),
            "judge_missing_from_reference": len(judge_missing_from_reference),
            "reference_canonical_extras": len(reference_canonical_extras),
            "spec_concrete_missing_from_reference": len(spec_concrete_missing_from_reference),
            "reference_concrete_extras": len(reference_concrete_extras),
            "direct_spec_not_in_appendix": len(direct_spec_not_in_appendix),
            "appendix_not_seen_directly_in_spec": len(appendix_not_in_direct_spec),
        },
    }
    write_json(out_dir / "summary.json", summary)
    (out_dir / "summary.md").write_text(build_markdown_summary(summary), encoding="utf-8")

    print(f"Compile commands: {compile_commands if compile_commands else 'not found; scanned src tree'}")
    print(f"Judge canonical ops: {len(judge_canonical)}")
    print(f"Appendix concrete ops: {len(appendix_ops)}")
    print(f"Direct op-like tokens from spec: {len(direct_spec_tokens)}")
    print(f"Materialized spec concrete ops: {len(materialized_spec)}")
    print(f"Compiled source files scanned: {len(compiled_source_files)}")
    print(f"Reference raw exports: {len(raw_reference_exports)}")
    print(f"Reference normalized ops: {len(normalized_reference_exports)}")
    print(f"Judge canonical missing from materialized spec: {len(judge_missing_from_materialized_spec)}")
    print(f"Judge canonical missing from reference: {len(judge_missing_from_reference)}")
    print(f"Concrete spec names missing from reference: {len(spec_concrete_missing_from_reference)}")
    print(f"Reports written to: {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())