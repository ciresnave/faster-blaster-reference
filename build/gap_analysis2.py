#!/usr/bin/env python3
"""
Extract all fb_* ops from uncovered spec sections (using plain-text matching).
"""
import re, os, subprocess

SPEC = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'
BASE = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
LIB  = os.path.join(BASE, 'build', 'libblas_lapack_reference.a')

with open(SPEC, encoding='utf-8', errors='replace') as f:
    content = f.read()

# Symbols in compiled library
result = subprocess.run(['llvm-nm', '--defined-only', '--format=posix', LIB],
                        capture_output=True, text=True)
defined = set()
for line in result.stdout.splitlines():
    p = line.split()
    if len(p) >= 2 and p[1] in ('T', 't', 'W', 'w'):
        defined.add(p[0])

# Test files content
tested = set()
for d in os.listdir(os.path.join(BASE, 'tests')):
    td = os.path.join(BASE, 'tests', d)
    if not os.path.isdir(td):
        continue
    for fn in os.listdir(td):
        if fn.startswith('test_') and fn.endswith('.c'):
            try:
                with open(os.path.join(td, fn), encoding='utf-8', errors='replace') as tf:
                    src = tf.read()
                for called in re.findall(r'\b(fb_[a-z][a-z0-9_]+)\s*\(', src):
                    tested.add(called.lower())
            except OSError:
                pass

SKIP = {
    'Overview',
    'BLAS LEVEL 1: Vector Operations',
    'BLAS LEVEL 2: Matrix-Vector Operations',
    'BLAS LEVEL 3: Matrix-Matrix Operations',
    'BLAS SUMMARY',
    'LAPACK: Linear Algebra Package',
    'COMBINED SUPERSET (EXACT COUNTS)',
    'COMPREHENSIVE OPERATION COUNT',
    'Recommended vtable Structure',
    'Implementation Strategy',
    'SPARSE BLAS OPERATIONS (Inspector-Executor Interface)',
    'EXTENDED MATH FUNCTIONS',
    'RANDOM NUMBER GENERATION',
    '9. Fast Fourier Transform (FFT) Operations',
    # Aliases/unified sections — defined elsewhere
    '6. UNIFIED LINEAR ALGEBRA OPERATIONS',
    'BLAS-LIKE EXTENSIONS (Aliases to Unified Implementations) (Aliases to Unified Implementations)',
}

parts = re.split(r'\n(?=## )', content)

all_missing_impl = []
all_missing_test = []
grand_total = 0

for part in parts:
    hm = re.match(r'^## (.+)', part)
    if not hm or hm.group(1) in SKIP:
        continue
    header = hm.group(1)
    if 'LAPACK' in header:
        continue

    # Use both backtick and plain-text op names
    ops = sorted(set(re.findall(r'\b(fb_[a-z][a-z0-9_]+)\b', part)))
    if not ops:
        continue

    missing_impl = [op for op in ops if op not in defined]
    has_test_ops = [op for op in ops if op.lower() in tested]
    complete = len(ops) - len(missing_impl)  # has impl (test check separate)

    grand_total += len(ops)
    pct = 100 * complete / len(ops) if ops else 0
    print(f"=== {header} ({complete}/{len(ops)} impl, {pct:.0f}%) ===")
    if missing_impl:
        all_missing_impl.append((header, missing_impl))
        for op in sorted(missing_impl):
            print(f"  MISSING: {op}")
    else:
        no_test = [op for op in ops if op.lower() not in tested]
        if no_test:
            for op in no_test:
                print(f"  NO TEST: {op}")
    print()

print("=" * 70)
print(f"Grand total ops in uncovered sections: {grand_total}")
total_missing = sum(len(v) for _, v in all_missing_impl)
print(f"Missing implementation: {total_missing}")
print()
print("Summary of missing by section:")
for hdr, ops in all_missing_impl:
    print(f"  {hdr}: {len(ops)} missing")
