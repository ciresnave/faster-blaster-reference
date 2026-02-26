from pathlib import Path
from collections import Counter

missing = [x.strip() for x in Path('build/appendix_missing_in_reference.txt').read_text(encoding='utf-8').splitlines() if x.strip()]
bl = [x for x in missing if x.startswith(('p','s','d','c','z')) and not x.startswith(('cblas_','mkl_','fb_'))]
print('blas_lapack_style_missing', len(bl))
print('prefix_counts', Counter(x[0] for x in bl))
print('sample_first_60')
for x in bl[:60]:
    print(x)
