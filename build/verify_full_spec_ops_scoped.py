import re
from pathlib import Path
import subprocess

spec = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md")
lib = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/libblas_lapack_reference.a")
src_root = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")
inc_root = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/include")

text = spec.read_text(encoding='utf-8', errors='replace')

# Split into top-level ## sections
sec_re = re.compile(r'^##\s+(.+)$', re.M)
heads = list(sec_re.finditer(text))
sections = []
for i, m in enumerate(heads):
    start = m.end()
    end = heads[i+1].start() if i+1 < len(heads) else len(text)
    sections.append((m.group(1).strip(), text[start:end]))

# Keep only operation-bearing sections
allow_keywords = [
    'BLAS LEVEL', 'LAPACK: Linear Algebra Package', 'SPARSE BLAS OPERATIONS',
    'UNIFIED LINEAR ALGEBRA', 'BLAS-LIKE EXTENSIONS', 'SCALAPACK',
    'EXTENDED MATH FUNCTIONS', 'RANDOM NUMBER GENERATION',
    'Fast Fourier Transform', 'Tensor Operations', 'Parallel Primitives',
    'Collective Communications', 'Deep Learning Primitives',
    'Data Fitting & Statistics', 'Data Analytics & ML Algorithms',
    'Low-Precision GEMM', 'Geometric Deep Learning',
    'Computational Chemistry & Materials Science'
]

def in_scope(h):
    return any(k.lower() in h.lower() for k in allow_keywords)

scoped = [(h,s) for h,s in sections if in_scope(h)]

ops = set()
exclude_upper = {'BLAS','LAPACK','TOTAL','LEVEL','NONE','UNIFIED','API','CPU','GPU','FFT','RNG'}

for h, sec in scoped:
    # BLAS/LAPACK style ops from numbered lists/backticks
    for line in sec.splitlines():
        if re.match(r'^\s*\d+\.', line):
            for tok in re.findall(r'`([A-Za-z][A-Za-z0-9_]*)`', line):
                lo = tok.lower()
                if tok.isupper() and tok not in exclude_upper and not tok.startswith('FB_') and len(tok) >= 3:
                    ops.add(lo)
                if lo.startswith('fb_') and not lo.endswith('_t') and 'vtable' not in lo:
                    ops.add(lo)

    # fb_* ops from backticks and prototype-style usage
    for tok in re.findall(r'`(fb_[a-z][a-z0-9_]*)`', sec):
        lo = tok.lower()
        if not lo.endswith('_t') and 'vtable' not in lo:
            ops.add(lo)
    for tok in re.findall(r'\b(fb_[a-z][a-z0-9_]*)\s*\(', sec):
        lo = tok.lower()
        if not lo.endswith('_t') and 'vtable' not in lo:
            ops.add(lo)

# Defined symbols from static library
nm = subprocess.run(['llvm-nm','--defined-only','--format=posix', str(lib)], capture_output=True, text=True, check=False)
symbols = set()
for ln in nm.stdout.splitlines():
    p = ln.split()
    if len(p) >= 2 and p[1] in {'T','t','W','w'}:
        symbols.add(p[0].lower())

# C file stems (classic op fallback)
file_stems = set(p.stem.lower() for p in src_root.rglob('*.c'))

# Extract fb_* function definitions (source + headers, catches static inline too)
def_re = re.compile(r'\b(fb_[a-z][a-z0-9_]*)\s*\([^;{}]*\)\s*\{', re.S)
fb_defs = set()
for p in list(src_root.rglob('*.c')) + list(inc_root.rglob('*.h')):
    try:
        data = p.read_text(encoding='utf-8', errors='replace')
    except Exception:
        continue
    for name in def_re.findall(data):
        fb_defs.add(name.lower())

synonyms = {'cnrm2':['scnrm2'], 'znrm2':['dznrm2']}

missing = []
for op in sorted(ops):
    if op.startswith('fb_'):
        ok = (op in symbols) or (op in fb_defs)
    else:
        cands = [op, f'{op}_', f'{op}_ref', f'cblas_{op}']
        for s in synonyms.get(op, []):
            cands.extend([s, f'{s}_', f'{s}_ref', f'cblas_{s}'])
        ok = any(c in symbols for c in cands) or any(c in file_stems for c in [op] + synonyms.get(op, []))
    if not ok:
        missing.append(op)

implemented = len(ops) - len(missing)
print(f'SCOPED_SECTIONS={len(scoped)}')
print(f'SPEC_OPS_EXTRACTED={len(ops)}')
print(f'IMPLEMENTED={implemented}')
print(f'MISSING={len(missing)}')
print(f'COVERAGE={(implemented/len(ops)*100 if ops else 0):.2f}%')

from collections import Counter
c = Counter('fb_' if o.startswith('fb_') else o[0] for o in ops)
print('PREFIX_BREAKDOWN=' + str(dict(sorted(c.items()))))

print('--- MISSING_START ---')
for op in missing:
    print(op)
print('--- MISSING_END ---')

Path('build/spec_coverage_missing_ops_scoped.txt').write_text('\n'.join(missing), encoding='utf-8')
print('WROTE=build/spec_coverage_missing_ops_scoped.txt')
