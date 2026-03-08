"""Add FBR_EXPORT to ScaLAPACK p*_ function declarations and definitions."""
import re

base = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference'

# --- 1. Patch scalapack_reference.h ---
hdr_path = base + r'\include\scalapack_reference.h'
with open(hdr_path, 'r', encoding='utf-8') as f:
    h = f.read()

# Add fbr_export.h include if not already there
if 'fbr_export.h' not in h:
    h = h.replace('#include "blas_attributes.h"', '#include "fbr_export.h"\n#include "blas_attributes.h"')

# Add FBR_EXPORT to function declarations for Fortran-style p*_ functions only
# (with trailing underscore — those are matched by fb_classify_symbol as FB_CONV_FORTRAN)
h = re.sub(r'^(void|int|float|double|float _Complex|double _Complex)(\s+p[a-z]+_\s*\()',
           r'FBR_EXPORT \1\2', h, flags=re.MULTILINE)

with open(hdr_path, 'w', encoding='utf-8') as f:
    f.write(h)

added_h = len(re.findall(r'^FBR_EXPORT\s+(?:void|int|float|double)', h, re.MULTILINE))
print(f'Header: {added_h} FBR_EXPORT function declarations')

# --- 2. Patch scalapack_reference.c ---
src_path = base + r'\src\scalapack\scalapack_reference.c'
with open(src_path, 'r', encoding='utf-8') as f:
    c = f.read()

# Add fbr_export.h if not already there
if 'fbr_export.h' not in c:
    c = c.replace('#include "scalapack_reference.h"', '#include "fbr_export.h"\n#include "scalapack_reference.h"')

# Add FBR_EXPORT to function definitions (p[a-z]+_ with trailing underscore)
c = re.sub(r'^(void|int|float|double)(\s+p[a-z]+_\s*\()',
           r'FBR_EXPORT \1\2', c, flags=re.MULTILINE)

with open(src_path, 'w', encoding='utf-8') as f:
    f.write(c)

added_c = len(re.findall(r'^FBR_EXPORT\s+(?:void|int|float|double)', c, re.MULTILINE))
print(f'Source: {added_c} FBR_EXPORT function definitions')

print('Done!')
