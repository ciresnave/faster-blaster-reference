#!/usr/bin/env python3
"""Categorize all spec operations that have source but no test."""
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
src_map = {}
for d in src_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        for fn in os.listdir(path):
            if fn.endswith('.c'):
                src_map[fn[:-2].lower()] = (os.path.join(path, fn), d)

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

missing = sorted((lapack_names & set(src_map)) - tested)

cats = {
    'void_exact': [],    # void funcname_() defined with exact filename match
    'nonvoid_exact': [], # double/float funcname_() defined
    'wrong_func': [],    # file only defines void othername_() — real function missing
    'no_func': [],       # no function definition found at all
}

for name in missing:
    fpath, fcat = src_map[name]
    content = open(fpath, encoding='utf-8', errors='replace').read()

    exact_void = re.escape(name)
    if re.search(r'(?:LAPACK_KERNEL\s+)?void\s+' + exact_void + r'_\s*\([^)]*\)\s*\{',
                 content, re.DOTALL):
        cats['void_exact'].append((name, fpath, fcat))

    elif re.search(r'(?:double|float|int)\s+' + exact_void + r'_\s*\([^)]*\)\s*\{',
                   content, re.DOTALL):
        m = re.search(r'(double|float|int)\s+' + exact_void + r'_\s*\(([^)]*)\)\s*\{',
                      content, re.DOTALL)
        cats['nonvoid_exact'].append((
            name, fpath, fcat,
            m.group(1),
            re.sub(r'\s+', ' ', m.group(2)).strip()
        ))

    elif re.search(r'(?:LAPACK_KERNEL\s+)?void\s+\w+_\s*\([^)]*\)\s*\{', content, re.DOTALL):
        m = re.search(r'(?:LAPACK_KERNEL\s+)?void\s+(\w+_)\s*\([^)]*\)\s*\{', content, re.DOTALL)
        cats['wrong_func'].append((name, fpath, fcat, m.group(1) if m else '?'))

    else:
        cats['no_func'].append((name, fpath, fcat))

print(f"A) void funcname_() exact match: {len(cats['void_exact'])}")
for n, p, c in cats['void_exact']:
    print(f"   {n.upper():<24} [{c.split('/')[-1]}]")

print(f"\nB) non-void funcname_() exact: {len(cats['nonvoid_exact'])}")
for n, p, c, rt, sig in cats['nonvoid_exact']:
    print(f"   {n.upper():<24} returns {rt} [{c.split('/')[-1]}]  sig: {sig[:50]}")

print(f"\nC) file defines wrong func name: {len(cats['wrong_func'])}")
for n, p, c, fn in cats['wrong_func']:
    print(f"   {n.upper():<24} -> file defines {fn}")

print(f"\nD) no function def found: {len(cats['no_func'])}")
for n, p, c in cats['no_func']:
    print(f"   {n.upper():<24} [{c.split('/')[-1]}]")
