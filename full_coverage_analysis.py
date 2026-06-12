#!/usr/bin/env python3
"""
Comprehensive coverage analysis - extract all ops from spec's numbered lists
and compare against tests + source files.
"""

import re
import os
from collections import defaultdict

SUPERSET_PATH = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md"
TESTS_ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests"
SRC_ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src"
OUTPUT_ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"

with open(SUPERSET_PATH, 'r', encoding='utf-8') as f:
    content = f.read()

# Read only the standard BLAS + LAPACK sections (lines 1 to ~1800)
# Section 1748+ is "COMBINED SUPERSET" which lists non-BLAS things
lines = content.split('\n')
# Find end of LAPACK section
lapack_end = 1800
for i, line in enumerate(lines):
    if i > 1744 and '## SPARSE BLAS' in line:
        lapack_end = i
        break

blas_lapack_content = '\n'.join(lines[:lapack_end])

# Extract all op names from backtick-formatted items in numbered lists
# Pattern: "1. `SGETRF` - description"
# Also: "1. `SGETRF`" at start of numbered list
all_ops = set()

# Primary extraction: backtick names in lists
# e.g. `SAXPY`, `saxpy_ref`, etc.
for m in re.finditer(r'`([A-Z][A-Z0-9_]{2,})`', blas_lapack_content):
    name = m.group(1).lower()
    # Filter out non-ops
    if any(name.startswith(p) for p in ('s','d','c','z','i','sc','dz')) and len(name) >= 4:
        all_ops.add(name)

print(f"Ops from spec (BLAS+LAPACK sections): {len(all_ops)}")

# Also extract from numbered list lines like:
# "1. `SGETRF` - LU factorization"
for m in re.finditer(r'^\s*\d+\.\s+`([A-Z][A-Z0-9_]{2,})`', blas_lapack_content, re.MULTILINE):
    name = m.group(1).lower()
    all_ops.add(name)

print(f"Ops from spec (after numbered list scan): {len(all_ops)}")


def normalize_symbol(name):
    name = name.lower()
    for prefix in ('cblas_', 'lapacke_'):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    if name.endswith('_ref'):
        name = name[:-4]
    elif name.endswith('_'):
        name = name[:-1]
    return name


def extract_ops_from_text(text, valid_ops):
    hits = set()
    for match in re.finditer(r'\b([A-Za-z_][A-Za-z0-9_]*)\s*\(', text):
        symbol = normalize_symbol(match.group(1))
        if symbol in valid_ops:
            hits.add(symbol)
    return hits


def collect_ops_from_files(scan_root, include_file, valid_ops):
    hits = defaultdict(set)
    for root, dirs, files in os.walk(scan_root):
        for filename in files:
            if not include_file(filename):
                continue

            path = os.path.join(root, filename)
            file_hits = set()

            stem = normalize_symbol(os.path.splitext(filename)[0])
            if stem in valid_ops:
                file_hits.add(stem)

            try:
                with open(path, 'r', encoding='utf-8', errors='ignore') as fh:
                    file_hits.update(extract_ops_from_text(fh.read(), valid_ops))
            except OSError:
                continue

            for op in file_hits:
                hits[op].add(path)

    return hits

# ---- Collect existing tests ----
existing_tests = collect_ops_from_files(
    TESTS_ROOT,
    lambda filename: filename.endswith('.c') and filename.startswith('test_'),
    all_ops,
)

print(f"Ops with tests: {len(existing_tests)}")

# ---- Collect existing source files ----
existing_src = collect_ops_from_files(
    SRC_ROOT,
    lambda filename: filename.endswith('.c') and not filename.startswith('test_') and not filename.endswith('_stubs.c'),
    all_ops,
)

print(f"Ops with source hits: {len(existing_src)}")

# ---- Find gaps ----
missing_tests = sorted([op for op in all_ops if op not in existing_tests])
missing_src = sorted([op for op in all_ops if op not in existing_src])
missing_both = sorted([op for op in all_ops if op not in existing_tests and op not in existing_src])

print(f"\nMissing tests: {len(missing_tests)}")
print(f"Missing source: {len(missing_src)}")
print(f"Missing both test AND source: {len(missing_both)}")

# ---- Categorize by LAPACK section ----
def get_section(op):
    # Check which section of the spec this op comes from
    # by searching for first occurrence
    pos = blas_lapack_content.lower().find(f'`{op}`')
    if pos == -1:
        return 'unknown'
    # Find the nearest section header before this position  
    sections = [(m.start(), m.group()) for m in re.finditer(r'^### (BLAS LEVEL \d|LAPACK \w+)', blas_lapack_content, re.MULTILINE)]
    sec = 'unknown'
    for s_pos, s_name in sections:
        if s_pos <= pos:
            sec = s_name
    return sec

# Categorize missing tests
from collections import defaultdict
by_section = defaultdict(list)
for op in missing_tests:
    sec = get_section(op)
    by_section[sec].append(op)

print("\n--- Missing tests by section ---")
for sec, ops in sorted(by_section.items()):
    print(f"  {sec}: {len(ops)}")
    for op in ops[:5]:
        print(f"    {op}")
    if len(ops) > 5:
        print(f"    ... and {len(ops)-5} more")

# ---- Write actionable files ----
# Missing tests only (have source but no test)
missing_tests_only = sorted([op for op in missing_tests if op in existing_src])
# Missing source+test
missing_all = sorted([op for op in missing_tests if op not in existing_src])

with open(os.path.join(OUTPUT_ROOT, 'missing_tests_need_test_only.txt'), 'w') as f:
    for op in missing_tests_only:
        f.write(op + '\n')

with open(os.path.join(OUTPUT_ROOT, 'missing_ops_need_src_and_test.txt'), 'w') as f:
    for op in missing_all:
        f.write(op + '\n')

print(f"\nOps that HAVE source but NEED tests: {len(missing_tests_only)}")
for op in missing_tests_only:
    paths = sorted(existing_src.get(op, []))
    print(f"  {op} -> {', '.join(paths) if paths else '?'}")

print(f"\nOps that need BOTH source AND test: {len(missing_all)}")
for op in missing_all:
    print(f"  {op}")

# ---- Also check: tests with no corresponding source FILE (might be in headers) ----
# Get all .h function declarations
existing_decls = set()
for root, dirs, files in os.walk(SRC_ROOT):
    for f in files:
        if f.endswith('.h') or f.endswith('.c'):
            try:
                with open(os.path.join(root, f), 'r', encoding='utf-8', errors='ignore') as fh:
                    src = fh.read()
                existing_decls.update(extract_ops_from_text(src, all_ops))
            except OSError:
                pass

# Also scan includes
for root, dirs, files in os.walk(r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\include"):
    for f in files:
        if f.endswith('.h'):
            try:
                with open(os.path.join(root, f), 'r', encoding='utf-8', errors='ignore') as fh:
                    src = fh.read()
                existing_decls.update(extract_ops_from_text(src, all_ops))
            except OSError:
                pass

print(f"\nTotal function declarations (from src + includes): {len(existing_decls)}")
missing_from_decls = sorted([op for op in missing_all if op not in existing_decls])
print(f"Ops missing BOTH tests AND source declarations: {len(missing_from_decls)}")
for op in missing_from_decls:
    print(f"  {op}")
