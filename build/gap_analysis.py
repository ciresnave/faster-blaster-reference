#!/usr/bin/env python3
"""
Full gap analysis: which spec sections not yet in audit, and what ops they define.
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
    parts = line.split()
    if len(parts) >= 2 and parts[1] in ('T', 't', 'W', 'w'):
        defined.add(parts[0])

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

# Sections already covered by the existing audit
ALREADY_COVERED = {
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
    '6. UNIFIED LINEAR ALGEBRA OPERATIONS',
    'BLAS-LIKE EXTENSIONS (Aliases to Unified Implementations) (Aliases to Unified Implementations)',
}

parts = re.split(r'\n(?=## )', content)

grand_total = 0
grand_missing_impl = 0
grand_missing_test = 0

for part in parts:
    hm = re.match(r'^## (.+)', part)
    if not hm or hm.group(1) in ALREADY_COVERED:
        continue
    header = hm.group(1)
    if 'LAPACK' in header:
        continue

    ops = sorted(set(re.findall(r'`(fb_[a-z][a-z0-9_]+)`', part)))
    if not ops:
        continue

    missing_impl = [op for op in ops if op not in defined]
    missing_test = [op for op in ops if op.lower() not in tested]
    complete = len(ops) - len(set(missing_impl) | set(missing_test))

    grand_total += len(ops)
    grand_missing_impl += len(missing_impl)
    grand_missing_test += len(set(missing_test) - set(missing_impl))

    pct = 100 * complete / len(ops) if ops else 0
    status = "OK" if complete == len(ops) else "XX"
    print(f"[{status}] {header[:65]:<65}  {complete:3}/{len(ops):3} ({pct:.0f}%)")
    if missing_impl:
        for op in sorted(missing_impl):
            print(f"    NO IMPL: {op}")
    if missing_test:
        shown = [op for op in sorted(missing_test) if op not in missing_impl]
        for op in shown:
            print(f"    NO TEST: {op}")
    print()

print(f"GRAND TOTAL (unchecked sections): {grand_total - grand_missing_impl - grand_missing_test}/{grand_total}")
print(f"  Missing impl: {grand_missing_impl}")
print(f"  Has impl but no test: {grand_missing_test}")
