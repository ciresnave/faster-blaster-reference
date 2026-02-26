import re
from pathlib import Path
import subprocess

spec = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md")
lib = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/libblas_lapack_reference.a")
src = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")

lines = spec.read_text(encoding='utf-8', errors='replace').splitlines()

ops = set()
exclude_upper = {'BLAS','LAPACK','TOTAL','LEVEL','NONE','UNIFIED','API','CPU','GPU','FFT','RNG'}

for line in lines:
    if re.match(r'^\s*\d+\.', line):
        for tok in re.findall(r'`([A-Za-z][A-Za-z0-9_]*)`', line):
            lo = tok.lower()
            if lo.startswith('fb_'):
                # Exclude obvious non-function types/struct names
                if lo.endswith('_t') or 'vtable' in lo or lo.endswith('_plugin'):
                    continue
                ops.add(lo)
            elif tok.isupper() and tok not in exclude_upper and not tok.startswith('FB_') and len(tok) >= 3:
                ops.add(lo)

nm = subprocess.run(['llvm-nm','--defined-only','--format=posix', str(lib)], capture_output=True, text=True, check=False)
symbols = set()
for ln in nm.stdout.splitlines():
    p = ln.split()
    if len(p) >= 2 and p[1] in {'T','t','W','w'}:
        symbols.add(p[0].lower())

file_stems = set(p.stem.lower() for p in src.rglob('*.c'))

synonyms = {'cnrm2':['scnrm2'], 'znrm2':['dznrm2']}

missing = []
for op in sorted(ops):
    if op.startswith('fb_'):
        cands = [op]
    else:
        cands = [op, f'{op}_', f'{op}_ref', f'cblas_{op}']
        for s in synonyms.get(op, []):
            cands.extend([s, f'{s}_', f'{s}_ref', f'cblas_{s}'])
    ok = any(c in symbols for c in cands) or any(c in file_stems for c in [op] + synonyms.get(op, []))
    if not ok:
        missing.append(op)

implemented = len(ops) - len(missing)
print(f'SPEC_OPS_EXTRACTED={len(ops)}')
print(f'IMPLEMENTED={implemented}')
print(f'MISSING={len(missing)}')
print(f'COVERAGE={(implemented/len(ops)*100 if ops else 0):.2f}%')
print('--- MISSING_START ---')
for op in missing:
    print(op)
print('--- MISSING_END ---')
Path('build/spec_coverage_missing_ops_refined.txt').write_text('\n'.join(missing), encoding='utf-8')
print('WROTE=build/spec_coverage_missing_ops_refined.txt')
