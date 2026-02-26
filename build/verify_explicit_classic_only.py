import re
from pathlib import Path
import subprocess

spec = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md")
lib = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/libblas_lapack_reference.a")
src = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")
inc = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/include")

text = spec.read_text(encoding='utf-8', errors='replace')
lines = text.splitlines()

# 1) Collect explicit BLAS/LAPACK tokens (numbered lines only, no wildcards)
explicit = set()
for line in lines:
    if not re.match(r'^\s*\d+\.', line):
        continue
    for tok in re.findall(r'`([A-Za-z][A-Za-z0-9_]+)`', line):
        if '?' in tok:
            continue
        if tok.startswith('FB_'):
            continue
        lo = tok.lower()
        # keep classic prefixed tokens only (no fb_/cblas_/mkl_ here)
        if re.match(r'^[sdcz][a-z0-9_]{2,}$', lo):
            explicit.add(lo)

# 2) symbols + defs
symbols = set()
if lib.exists():
    nm = subprocess.run(['llvm-nm','--defined-only','--format=posix',str(lib)], capture_output=True, text=True, check=False)
    for ln in nm.stdout.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1] in {'T','t','W','w'}:
            symbols.add(p[0].lower())

def_re = re.compile(r'\b([a-z_][a-z0-9_]*)\s*\([^;{}]*\)\s*\{', re.S)
defs = set()
for p in list(src.rglob('*.c')) + list(inc.rglob('*.h')):
    try:
        data = p.read_text(encoding='utf-8', errors='replace')
    except Exception:
        continue
    defs.update(x.lower() for x in def_re.findall(data))

stems = set(p.stem.lower() for p in src.rglob('*.c'))
syn = {'cnrm2':['scnrm2'], 'znrm2':['dznrm2']}

missing = []
for op in sorted(explicit):
    cands = [op, f'{op}_', f'{op}_ref', f'cblas_{op}']
    for alt in syn.get(op, []):
        cands += [alt, f'{alt}_', f'{alt}_ref', f'cblas_{alt}']
    ok = any(c in symbols for c in cands) or any(c in defs for c in cands) or op in stems or any(a in stems for a in syn.get(op, []))
    if not ok:
        missing.append(op)

print(f'EXPLICIT_CLASSIC_OPS={len(explicit)}')
print(f'MISSING_EXPLICIT_CLASSIC={len(missing)}')
if explicit:
    print(f'COVERAGE={(len(explicit)-len(missing))/len(explicit)*100:.2f}%')
print('MISSING_START')
for op in missing[:120]:
    print(op)
print('MISSING_END')
Path('build/explicit_classic_missing.txt').write_text('\n'.join(missing), encoding='utf-8')
print('WROTE=build/explicit_classic_missing.txt')
