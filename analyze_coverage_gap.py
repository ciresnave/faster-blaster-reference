#!/usr/bin/env python3
"""
Analyze coverage gap between FASTER-BLASTER-OPERATIONS-SUPERSET.md and
existing tests in faster-blaster-reference.
"""

import re
import os

SUPERSET_PATH = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md"
TESTS_ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests"
SRC_ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src"

# ---- Extract ops from superset ----
with open(SUPERSET_PATH, 'r', encoding='utf-8') as f:
    content = f.read()

# Extract all operation names from the doc
# They appear as `SAXPY`, `saxpy`, etc. in backticks
all_ops_raw = re.findall(r'`([A-Za-z][A-Za-z0-9_]{2,})`', content)

# Likely BLAS/LAPACK prefixes
PREFIXES = ('s','d','c','z','sc','dz')

skip_words = {
    'static', 'stddef', 'string', 'stdio', 'stdlib', 'size_t',
    'sgemm', 'dgemm',  # handled via aliases — keep these
    'src', 'cmake', 'struct', 'sizeof', 'switch', 'shape',
    'deep', 'data', 'delta', 'dtype',
}

seen = set()
spec_ops = []
for op in all_ops_raw:
    lo = op.lower()
    # Must start with a BLAS/LAPACK-style prefix
    if any(lo.startswith(p) for p in PREFIXES) and len(lo) >= 4 and lo not in skip_words:
        # Exclude C keywords / obvious non-ops
        if not re.match(r'^(static|struct|sizeof|switch|signed|short|spec|src|str|sys|set|state|score|skip|size|std)', lo):
            if lo not in seen:
                seen.add(lo)
                spec_ops.append(lo)

print(f"[Superset] Unique op names found: {len(spec_ops)}")

# ---- Collect existing tests ----
existing_tests = set()
for root, dirs, files in os.walk(TESTS_ROOT):
    for f in files:
        if f.endswith('.c') and f.startswith('test_'):
            # test_saxpy_basic.c -> saxpy
            name = f.replace('test_', '').replace('_basic.c', '').replace('.c', '')
            existing_tests.add(name.lower())

print(f"[Tests] Existing test files: {len(existing_tests)}")

# ---- Collect existing source implementations ----
existing_src = set()
for root, dirs, files in os.walk(SRC_ROOT):
    for f in files:
        if f.endswith('.c') and not f.startswith('test_') and not f.endswith('_wrappers.c') and not f.endswith('_stubs.c'):
            name = f.replace('.c', '').lower()
            existing_src.add(name)

print(f"[Src] Existing source files: {len(existing_src)}")

# ---- Find missing tests (have spec entry, no test) ----
missing_tests = []
for op in spec_ops:
    if op not in existing_tests:
        missing_tests.append(op)

print(f"\n[Gap] Operations in spec but WITHOUT tests: {len(missing_tests)}")

# ---- Find missing sources (have spec entry, no source) ----
missing_src = []
for op in spec_ops:
    if op not in existing_src:
        missing_src.append(op)

print(f"[Gap] Operations in spec but WITHOUT source: {len(missing_src)}")

# ---- Categorize by LAPACK section ----
blas_ops = [op for op in spec_ops if len(op) <= 8 and op[0] in 'sdcz']
lapack_ops = [op for op in spec_ops if op not in blas_ops]

print(f"\n--- Breakdown ---")
print(f"  BLAS-style (short): {len(blas_ops)}")
print(f"  LAPACK-style (longer): {len(lapack_ops)}")

# ---- Write missing tests to file ----
with open(r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\missing_tests.txt", 'w') as f:
    for op in sorted(missing_tests):
        f.write(op + '\n')
print(f"\nWrote {len(missing_tests)} missing tests to missing_tests.txt")

# Show some missing
print("\nSample missing:")
for op in sorted(missing_tests)[:30]:
    print(f"  {op}")
