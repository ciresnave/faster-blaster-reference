"""
Analyze remaining stubs in computational layer.
A stub is a function that just returns *info = -999 (or similar) with no real implementation.
"""
import os
import re

COMP_DIR = 'src/lapack/computational'

stubs = []
implemented = []

for fname in sorted(os.listdir(COMP_DIR)):
    if not fname.endswith('.c'):
        continue
    if fname.startswith('lapack_') or fname.endswith('_ref.c') or fname.endswith('_wrappers.c'):
        continue
    
    fpath = os.path.join(COMP_DIR, fname)
    with open(fpath, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
    
    # Count underscore functions
    underscore_funcs = re.findall(r'void\s+(\w+_)\s*\(', content)
    
    # Check if this is a stub: functions that only set *info = -999 or similar
    has_stub = ('*info = -999' in content or 
                ('*info = 0' in content and len(content) < 400 and 'for (' not in content and 'while (' not in content))
    
    # More nuanced: check if there's real computation
    has_real_logic = any(x in content for x in [
        'for (', 'while (', 'sqrt', 'fabsf', 'fabs', 'cblas_', 'blas_',
        'if (*n', 'if (n ==', 'memcpy', 'malloc', 'free(',
        '* alpha', '* beta', 'lda)', 'ldab)', 'scond'
    ])
    
    if has_stub and not has_real_logic:
        stubs.append(fname)
    else:
        implemented.append(fname)

print(f"Stubs (need implementation): {len(stubs)}")
print(f"Implemented: {len(implemented)}")
print(f"\nFirst 50 stubs by category:")

# Categorize by operation type
cats = {}
for f in stubs:
    base = f.replace('.c', '')
    # Remove precision prefix
    op = base.lstrip('sdcz')
    cats.setdefault(op, []).append(f)

# Sort by count of same operation
for op, files in sorted(cats.items(), key=lambda x: -len(x[1]))[:30]:
    print(f"  {op:30s} {len(files):2d} variants: {', '.join(sorted(files)[:4])}")
