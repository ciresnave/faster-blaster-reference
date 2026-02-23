#!/usr/bin/env python3
"""
Deep audit of LAPACK completeness in faster-blaster-reference.

For every operation listed in the LAPACK section of FASTER-BLASTER-OPERATIONS-SUPERSET.md:
1. Check that a Fortran wrapper <name>_ exists in the compiled library
2. Check that at least one test exists
3. Report any gaps

Usage:
  python3 build/audit_lapack_coverage.py
"""

import re
import os
import subprocess
import sys

SPEC  = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'
BASE  = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
LIB   = os.path.join(BASE, 'build', 'libblas_lapack_reference.a')

# ─── Step 1: extract all operation names from the LAPACK section of the spec ──

with open(SPEC, encoding='utf-8', errors='replace') as f:
    spec_text = f.read()

m = re.search(r'\n## LAPACK: Linear Algebra Package\n(.*?)(?=\n## |\Z)', spec_text, re.DOTALL)
if not m:
    sys.exit("ERROR: Could not find '## LAPACK: Linear Algebra Package' in spec")

lapack_text = m.group(1)

# Backtick-quoted names that look like LAPACK routines (prefix + 2+ chars)
raw_names = re.findall(r'`([A-Z][A-Z0-9]{2,})`', lapack_text)
# Filter: LAPACK names start with S/D/C/Z + 2+ letters, or I/L prefix
lapack_ops = sorted({
    n for n in raw_names
    if re.match(r'^[SDCZ][A-Z]{2,}|^[IL][A-Z]{2,}', n)
})

print(f"Spec LAPACK operations extracted: {len(lapack_ops)}")

# ─── Step 2: get actual symbols from compiled library ─────────────────────────

if not os.path.exists(LIB):
    sys.exit(f"ERROR: Library not found: {LIB}\nRun: cd build && cmake .. -G Ninja && ninja")

try:
    result = subprocess.run(
        ['llvm-nm', '--defined-only', '--format=posix', LIB],
        capture_output=True, text=True, check=False
    )
    nm_output = result.stdout
except FileNotFoundError:
    # Try 'nm' as fallback
    result = subprocess.run(
        ['nm', '--defined-only', '--format=posix', LIB],
        capture_output=True, text=True, check=False
    )
    nm_output = result.stdout

# Extract all defined symbols (Fortran convention: trailing _)
defined_symbols = set()
for line in nm_output.splitlines():
    parts = line.split()
    if len(parts) >= 2:
        sym = parts[0]
        # Only keep text/function symbols (T, t, W, w)
        if len(parts) >= 2 and parts[1] in ('T', 't', 'W', 'w'):
            defined_symbols.add(sym)

print(f"Symbols defined in library: {len(defined_symbols)}")

# ─── Step 3: collect all test executables from the build tree ─────────────────

build_tests_dirs = [
    os.path.join(BASE, 'build', 'tests'),
]
src_tests_dirs = [
    os.path.join(BASE, 'tests', d) for d in [
        'lapack_computational', 'lapack_auxiliary', 'lapack_drivers',
        'lapack_tier1', 'blas_l1', 'blas_l2', 'blas_l3',
        'fft', 'math_ext', 'parallel', 'rng', 'sparse', 'unified',
    ]
]

# Build name -> test file mapping from source test dirs
tested_names = set()
for d in src_tests_dirs:
    if not os.path.isdir(d):
        continue
    for fn in os.listdir(d):
        if fn.startswith('test_') and fn.endswith('.c'):
            name = fn[5:-2]  # strip test_ prefix and .c suffix
            if name.endswith('_basic'):
                name = name[:-6]
            tested_names.add(name.lower())

# Also check the tier1 and other test dirs
for d in [os.path.join(BASE, 'tests', 'lapack_tier1')]:
    if os.path.isdir(d):
        for fn in os.listdir(d):
            if fn.startswith('test_') and fn.endswith('.c'):
                name = fn[5:-2]
                if name.endswith('_basic'):
                    name = name[:-6]
                tested_names.add(name.lower())

print(f"Test files found: {len(tested_names)}")

# ─── Step 4: audit each spec operation ───────────────────────────────────────

missing_impl  = []  # no symbol in library
missing_test  = []  # no test file
complete      = []  # both present

for op in lapack_ops:
    op_lower = op.lower()
    fortran_sym = op_lower + '_'  # e.g. dgesv_

    has_impl = fortran_sym in defined_symbols
    has_test = op_lower in tested_names

    if not has_impl and not has_test:
        missing_impl.append((op, 'no_impl_no_test'))
    elif not has_impl:
        missing_impl.append((op, 'no_impl_has_test'))
    elif not has_test:
        missing_test.append(op)
    else:
        complete.append(op)

# ─── Step 5: report ──────────────────────────────────────────────────────────

print()
print("=" * 70)
print(f"LAPACK COMPLETENESS AUDIT REPORT")
print("=" * 70)
print(f"  Total spec operations:       {len(lapack_ops)}")
print(f"  Complete (impl + test):      {len(complete)}")
print(f"  Missing implementation:      {len(missing_impl)}")
print(f"  Missing test:                {len(missing_test)}")
print(f"  Coverage:                    {len(complete)/len(lapack_ops)*100:.1f}%")
print()

if missing_impl:
    print(f"MISSING IMPLEMENTATION ({len(missing_impl)}):")
    for op, reason in sorted(missing_impl):
        sym = op.lower() + '_'
        status = '(no test either)' if reason == 'no_impl_no_test' else '(has test, no impl)'
        print(f"  {op:<20} {sym:<22} {status}")
    print()

if missing_test:
    print(f"MISSING TEST ({len(missing_test)}):")
    for op in sorted(missing_test):
        print(f"  {op:<20} {op.lower()+'_'}")
    print()

if not missing_impl and not missing_test:
    print("✓ ALL LAPACK OPERATIONS HAVE BOTH IMPLEMENTATION AND TEST")
    print()

# ─── Step 6: spot-check a few critical operations ────────────────────────────

SPOT_CHECK = [
    'DGESV', 'SGESV', 'DGEMM', 'DPOTRF', 'DGETRF', 'DSYEV', 'DGESVD',
    'DGELSD', 'DSYGV', 'DTRTRS', 'ZLANGE', 'CLANGE', 'DSTEQR', 'DSYEVD',
]
print("SPOT-CHECK (critical operations):")
for op in SPOT_CHECK:
    op_lower = op.lower()
    sym = op_lower + '_'
    impl = '✓ impl' if sym in defined_symbols else '✗ MISSING impl'
    test = '✓ test' if op_lower in tested_names else '✗ MISSING test'
    print(f"  {op:<12} {impl:<20} {test}")
