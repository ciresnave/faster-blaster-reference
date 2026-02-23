#!/usr/bin/env python3
"""
Produce a detailed analysis of the 223 spec operations that have source but no test,
and the 27 with no source at all. Output structured data for fix planning.
"""
import os, re

base = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
superset = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'

with open(superset, encoding='utf-8', errors='replace') as f:
    spec = f.read()

quoted = re.findall(r'`([A-Z][A-Z0-9]{2,})`', spec)
lapack_names = set()
for name in quoted:
    if re.match(r'^[SDCZ][A-Z]{2,}', name) or re.match(r'^[IL][A-Z]{2,}', name):
        lapack_names.add(name.lower())

src_dirs = [
    'src/lapack/computational', 'src/lapack/auxiliary',
    'src/lapack/drivers', 'src/lapack/decomposition',
    'src/blas/level1', 'src/blas/level2', 'src/blas/level3'
]
# Map name → (filepath, category)
src_map = {}
for d in src_dirs:
    path = os.path.join(base, d)
    if os.path.isdir(path):
        cat = d.split('/')[-1]
        for f in os.listdir(path):
            if f.endswith('.c'):
                src_map[f[:-2].lower()] = (os.path.join(path, f), cat)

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

in_src = lapack_names & set(src_map.keys())
not_in_src = lapack_names - set(src_map.keys())

print("=" * 60)
print("DETAILED 223: IN SOURCE BUT NO TEST")
print("=" * 60)

missing_test = sorted(in_src - tested)
void_funcs = []
nonvoid_funcs = []

for name in missing_test:
    filepath, cat = src_map[name]
    try:
        content = open(filepath, encoding='utf-8', errors='replace').read()
    except:
        continue

    # Check if void funcname_() exists
    has_void = bool(re.search(r'(?:LAPACK_KERNEL\s+)?void\s+' + re.escape(name) + r'_\s*\(', content))
    # Check for non-void return
    rettype_m = re.search(r'(float|double|int)\s+' + re.escape(name) + r'_?\s*\(', content)
    rettype = rettype_m.group(1) if rettype_m else None

    # Extract best available signature
    sig = None
    if has_void:
        m = re.search(r'(?:LAPACK_KERNEL\s+)?void\s+' + re.escape(name) + r'_\s*\(([^)]+)\)', content, re.DOTALL)
        if m:
            sig = re.sub(r'\s+', ' ', m.group(1)).strip()
        void_funcs.append((name, cat, sig))
    elif rettype:
        m = re.search(r'(?:float|double|int)\s+' + re.escape(name) + r'_?\s*\(([^)]+)\)', content, re.DOTALL)
        if m:
            sig = re.sub(r'\s+', ' ', m.group(1)).strip()
        nonvoid_funcs.append((name, cat, rettype, sig))
    else:
        nonvoid_funcs.append((name, cat, 'unknown', sig))

print(f"\nvoid funcname_() → standard smoke test: {len(void_funcs)}")
for name, cat, sig in void_funcs[:5]:
    print(f"  {name.upper():<20} [{cat}]  sig: {str(sig)[:60]}")

print(f"\nnon-void or other → special test: {len(nonvoid_funcs)}")
for name, cat, rt, sig in nonvoid_funcs[:10]:
    print(f"  {name.upper():<20} [{cat}]  ret={rt}  sig: {str(sig)[:50]}")

print()
print("=" * 60)
print("27: NOT IN SOURCE")
print("=" * 60)
for name in sorted(not_in_src):
    # Check for similar file (lacpy, lascl, etc.)
    basename_no_prefix = name[1:]  # e.g. dlacpy → lacpy
    variants = [basename_no_prefix, name[2:]]  # also try without 2-char prefix
    found_similar = []
    for d in src_dirs:
        path = os.path.join(base, d)
        if os.path.isdir(path):
            for f in os.listdir(path):
                fb = f[:-2].lower()
                if fb == basename_no_prefix or fb == name[2:] or fb.endswith(basename_no_prefix):
                    found_similar.append(f"{d}/{f}")
    print(f"  {name.upper():<20} similar: {found_similar[:2] if found_similar else 'NONE'}")
