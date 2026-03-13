#!/usr/bin/env python3
"""Add FBR_EXPORT to generated stub files that are missing it."""
import os, re

comp_dir = r'src\lapack\computational'
fixed = 0
skipped = 0

for fname in sorted(os.listdir(comp_dir)):
    if not fname.endswith('.c'):
        continue
    fpath = os.path.join(comp_dir, fname)
    c = open(fpath, encoding='utf-8', errors='ignore').read()

    # Only fix our generated stubs (have 'Not yet implemented' marker)
    if 'Not yet implemented' not in c:
        skipped += 1
        continue

    fn = fname[:-2]

    # Skip if already has FBR_EXPORT on the Fortran func
    if ('FBR_EXPORT void ' + fn + '_') in c or ('FBR_EXPORT int ' + fn + '_') in c:
        skipped += 1
        continue

    # Add FBR_EXPORT before 'void fn_(' 
    new_c = re.sub(r'(?<![A-Z_])void ' + re.escape(fn) + r'_\(', 
                   'FBR_EXPORT void ' + fn + '_(', c)
    # Add FBR_EXPORT before 'void fn(' (no-underscore alias)
    new_c = re.sub(r'(?<![A-Z_])void ' + re.escape(fn) + r'\(', 
                   'FBR_EXPORT void ' + fn + '(', new_c)

    if new_c != c:
        with open(fpath, 'w', newline='\n', encoding='utf-8') as f2:
            f2.write(new_c)
        fixed += 1
    else:
        print(f'  WARN: no change for {fname}')
        skipped += 1

print(f'Fixed {fixed} stubs, skipped {skipped}')
