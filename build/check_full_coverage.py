#!/usr/bin/env python3
"""Find spec operations with no source file AND no test file."""
import re, os

base = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
superset = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'

with open(superset, encoding='utf-8', errors='replace') as f:
    spec = f.read()

quoted = re.findall(r'`([A-Z][A-Z0-9]{2,})`', spec)
lapack_names = {n.lower() for n in quoted if re.match(r'^[SDCZ][A-Z]{2,}|^[IL][A-Z]{2,}', n)}

src_dirs = [
    'src/lapack/computational', 'src/lapack/auxiliary', 'src/lapack/drivers',
    'src/lapack/decomposition', 'src/blas/level1', 'src/blas/level2', 'src/blas/level3'
]
src_set = set()
for d in src_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        for fn in os.listdir(path):
            if fn.endswith('.c'):
                src_set.add(fn[:-2].lower())

test_dirs = [
    'tests/lapack_computational', 'tests/lapack_auxiliary', 'tests/lapack_drivers',
    'tests/lapack_tier1',
    'tests/blas_l1', 'tests/blas_l2', 'tests/blas_l3',
    'tests/fft', 'tests/math_ext', 'tests/parallel', 'tests/rng', 'tests/sparse', 'tests/unified',
]
tested = set()
for d in test_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        for fn in os.listdir(path):
            if fn.startswith('test_') and fn.endswith('.c'):
                n = fn[5:-2]
                if n.endswith('_basic'):
                    n = n[:-6]
                tested.add(n)

# Check all source names also for multi-op files (e.g., gesv_ref.c may define dgesv_, sgesv_)
# For this we just check the simple filename mapping
no_src_no_test = sorted(lapack_names - src_set - tested)
no_src_has_test = sorted((lapack_names - src_set) & tested)
has_src_no_test = sorted((lapack_names & src_set) - tested)

print(f"Spec operations in LAPACK namespace: {len(lapack_names)}")
print(f"Have source file: {len(lapack_names & src_set)}")
print(f"Have test: {len(lapack_names & tested)}")
print()
print(f"NO source, NO test ({len(no_src_no_test)}): -- these need both source and test")
for n in no_src_no_test:
    print(f"  {n.upper()}")
print()
print(f"NO source, HAS test ({len(no_src_has_test)}): -- test exists, src in multi-op file")
for n in no_src_has_test[:20]:
    print(f"  {n.upper()}")
if len(no_src_has_test) > 20:
    print(f"  ... ({len(no_src_has_test) - 20} more)")
print()
print(f"HAS source, NO test ({len(has_src_no_test)}): -- need test generated")
for n in has_src_no_test:
    print(f"  {n.upper()}")
