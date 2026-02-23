#!/usr/bin/env python3
import os, re

base = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
superset = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'

with open(superset, encoding='utf-8', errors='replace') as f:
    spec = f.read()

# Extract backtick-quoted names like `DGETRF`, `SGEMV` etc.
quoted = re.findall(r'`([A-Z][A-Z0-9]{2,})`', spec)
# Filter to LAPACK/BLAS names: start with S/D/C/Z prefix + at least 3 chars total
lapack_names = set()
for name in quoted:
    if re.match(r'^[SDCZ][A-Z]{2,}', name) or re.match(r'^[IL][A-Z]{2,}', name):
        lapack_names.add(name.lower())

print(f"Names extracted from spec: {len(lapack_names)}")
print("Sample:", sorted(lapack_names)[:20])

# Get source basenames (lowercase)
src_dirs = [
    'src/lapack/computational', 'src/lapack/auxiliary',
    'src/lapack/drivers', 'src/lapack/decomposition',
    'src/blas/level1', 'src/blas/level2', 'src/blas/level3'
]
implemented = set()
for d in src_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        for f in os.listdir(path):
            if f.endswith('.c'):
                implemented.add(f[:-2].lower())

# Get test file basenames
test_dirs = [
    'tests/lapack_computational', 'tests/lapack_auxiliary', 'tests/lapack_drivers',
    'tests/blas_l1', 'tests/blas_l2', 'tests/blas_l3'
]
tested = set()
for d in test_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        for f in os.listdir(path):
            if f.startswith('test_') and f.endswith('.c'):
                name = f[5:-2].lower()
                if name.endswith('_basic'):
                    name = name[:-6]
                tested.add(name)

print(f'\nSource files: {len(implemented)}')
print(f'Test files: {len(tested)}')

in_src = lapack_names & implemented
not_in_src = lapack_names - implemented
in_test = lapack_names & tested

print(f'\nSpec names with source: {len(in_src)} / {len(lapack_names)}')
print(f'Spec names with test:   {len(in_test)} / {len(lapack_names)}')

print(f'\n--- NOT in source ({len(not_in_src)}) ---')
for n in sorted(not_in_src):
    has_test = n in tested
    print(f'  {n.upper():<24} test: {"yes" if has_test else "NO"}')

print(f'\n--- In source but NO test ({len(in_src - tested)}) ---')
for n in sorted(in_src - tested):
    print(f'  {n.upper()}')
