from pathlib import Path
from collections import defaultdict

missing = [ln.strip() for ln in Path('build/appendix_missing_in_reference.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]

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

out = Path('build/appendix_missing_grouped.md')
with out.open('w', encoding='utf-8') as f:
    f.write('# Missing operations from appendix vs faster-blaster-reference\n\n')
    f.write(f'- Total missing: {len(missing)}\n\n')
    for k in sorted(cats):
        f.write(f'## {k} ({len(cats[k])})\n\n')
        for op in sorted(cats[k]):
            f.write(f'- {op}\n')
        f.write('\n')

print(out)
