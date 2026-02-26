import re
from pathlib import Path
import subprocess
from collections import defaultdict

appendix = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-LIST-APPENDIX.md")
lib = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/libblas_lapack_reference.a")
src_root = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")
inc_root = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/include")

text = appendix.read_text(encoding='utf-8', errors='replace')

m = re.search(r"```text\n(.*?)\n```", text, re.S)
if not m:
    raise SystemExit("Could not find code block in appendix")
ops = [ln.strip().lower() for ln in m.group(1).splitlines() if ln.strip()]
ops = sorted(set(ops))

# Gather defined symbols from built library
symbols = set()
if lib.exists():
    nm = subprocess.run(['llvm-nm', '--defined-only', '--format=posix', str(lib)], capture_output=True, text=True, check=False)
    for ln in nm.stdout.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1] in {'T','t','W','w'}:
            symbols.add(p[0].lower())

# Gather function definitions from source + headers (for static inline aliases)
def_re = re.compile(r'\b([a-z_][a-z0-9_]*)\s*\([^;{}]*\)\s*\{', re.S)
func_defs = set()
for p in list(src_root.rglob('*.c')) + list(inc_root.rglob('*.h')):
    try:
        data = p.read_text(encoding='utf-8', errors='replace')
    except Exception:
        continue
    for fn in def_re.findall(data):
        func_defs.add(fn.lower())

file_stems = set(p.stem.lower() for p in src_root.rglob('*.c'))

synonyms = {
    'cnrm2': ['scnrm2'],
    'znrm2': ['dznrm2'],
}

missing = []
implemented = []

for op in ops:
    cands = [op]

    if op.startswith(('s','d','c','z','p')) and not op.startswith(('cblas_','mkl_','mkl_jit_','fb_')):
        cands.extend([f'{op}_', f'{op}_ref', f'cblas_{op}'])

    for alt in synonyms.get(op, []):
        cands.extend([alt, f'{alt}_', f'{alt}_ref', f'cblas_{alt}'])

    ok = any(c in symbols for c in cands) or any(c in func_defs for c in cands) or op in file_stems

    if ok:
        implemented.append(op)
    else:
        missing.append(op)

# Categorize missing
cats = defaultdict(list)
for op in missing:
    if op.startswith('fb_dnn_'):
        cats['fb_dnn'].append(op)
    elif op.startswith('fb_fft_'):
        cats['fb_fft'].append(op)
    elif op.startswith('fb_sparse_'):
        cats['fb_sparse'].append(op)
    elif op.startswith('fb_stats_'):
        cats['fb_stats'].append(op)
    elif op.startswith('fb_rng_'):
        cats['fb_rng'].append(op)
    elif op.startswith('fb_v'):
        cats['fb_vmath'].append(op)
    elif op.startswith('fb_'):
        cats['fb_other'].append(op)
    elif op.startswith('cblas_'):
        cats['cblas_ext'].append(op)
    elif op.startswith('mkl_'):
        cats['mkl_ext'].append(op)
    elif op.startswith(('p','s','d','c','z')):
        cats['blas_lapack_style'].append(op)
    else:
        cats['other'].append(op)

out = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/appendix_missing_in_reference.txt")
out.write_text('\n'.join(missing), encoding='utf-8')

summary = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build/appendix_missing_summary.txt")
with summary.open('w', encoding='utf-8') as f:
    f.write(f"TOTAL_APPENDIX_OPS={len(ops)}\n")
    f.write(f"IMPLEMENTED={len(implemented)}\n")
    f.write(f"MISSING={len(missing)}\n")
    f.write(f"COVERAGE={(len(implemented)/len(ops)*100 if ops else 0):.2f}%\n")
    f.write("\nCATEGORY_BREAKDOWN\n")
    for k in sorted(cats):
        f.write(f"{k}={len(cats[k])}\n")

print(f"TOTAL_APPENDIX_OPS={len(ops)}")
print(f"IMPLEMENTED={len(implemented)}")
print(f"MISSING={len(missing)}")
print(f"COVERAGE={(len(implemented)/len(ops)*100 if ops else 0):.2f}%")
print("CATEGORY_BREAKDOWN")
for k in sorted(cats):
    print(f"{k}={len(cats[k])}")
print(f"MISSING_LIST={out}")
print(f"SUMMARY={summary}")
