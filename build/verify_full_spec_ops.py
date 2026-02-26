import re
from pathlib import Path
import subprocess

spec = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md")
lib = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/libblas_lapack_reference.a")
src = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")

text = spec.read_text(encoding='utf-8', errors='replace')
lines = text.splitlines()

ops = set()

exclude_upper = {
    'BLAS','LAPACK','TOTAL','LEVEL','NONE','UNIFIED','API','CPU','GPU','FFT','RNG',
    'FP32','FP64','BF16','FP16','FP8','INT8','C32','C64'
}

# 1) Numbered list lines: pull backticked tokens + first token after number
for line in lines:
    if re.match(r'^\s*\d+\.', line):
        for tok in re.findall(r'`([A-Za-z][A-Za-z0-9_]*)`', line):
            lo = tok.lower()
            if lo.startswith('fb_'):
                ops.add(lo)
            elif tok.isupper() and tok not in exclude_upper and not tok.startswith('FB_') and len(tok) >= 3:
                ops.add(lo)
        # fallback if not backticked
        m = re.match(r'^\s*\d+\.\s*([A-Za-z][A-Za-z0-9_]*)\b', line)
        if m:
            tok = m.group(1)
            lo = tok.lower()
            if lo.startswith('fb_'):
                ops.add(lo)
            elif tok.isupper() and tok not in exclude_upper and not tok.startswith('FB_') and len(tok) >= 3:
                ops.add(lo)

# 2) Any fb_* token anywhere in doc (backticks or plain)
for tok in re.findall(r'\b(fb_[a-z][a-z0-9_]*)\b', text):
    ops.add(tok.lower())

# Extract defined symbols from compiled static library
nm = subprocess.run(['llvm-nm','--defined-only','--format=posix', str(lib)], capture_output=True, text=True, check=False)
symbols = set()
for ln in nm.stdout.splitlines():
    p = ln.split()
    if len(p) >= 2 and p[1] in {'T','t','W','w'}:
        symbols.add(p[0].lower())

# Source file stems (fallback evidence)
file_stems = set(p.stem.lower() for p in src.rglob('*.c'))

# alias/synonym map for canonical BLAS names in spec
synonyms = {
    'cnrm2': ['scnrm2'],
    'znrm2': ['dznrm2'],
}

missing = []
implemented = []

for op in sorted(ops):
    cands = []
    if op.startswith('fb_'):
        cands = [op]
    else:
        cands = [op, f'{op}_', f'{op}_ref', f'cblas_{op}']
        if op in synonyms:
            for s in synonyms[op]:
                cands.extend([s, f'{s}_', f'{s}_ref', f'cblas_{s}'])

    ok = any(c in symbols for c in cands) or any(c in file_stems for c in [op] + synonyms.get(op, []))
    if ok:
        implemented.append(op)
    else:
        missing.append(op)

print(f'SPEC_OPS_EXTRACTED={len(ops)}')
print(f'IMPLEMENTED={len(implemented)}')
print(f'MISSING={len(missing)}')
if ops:
    print(f'COVERAGE={(len(implemented)/len(ops))*100:.2f}%')

print('--- MISSING_SAMPLE_START ---')
for op in missing[:120]:
    print(op)
print('--- MISSING_SAMPLE_END ---')

# Save full list for reproducibility
out = Path('build/spec_coverage_missing_ops.txt')
out.write_text('\n'.join(missing), encoding='utf-8')
print(f'WROTE={out}')
