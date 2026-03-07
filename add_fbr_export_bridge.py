#!/usr/bin/env python3
"""Add FBR_EXPORT to Fortran-style (underscore-suffix) function definitions
in blas_fortran_bridge.c, skipping _ref functions which are internal."""

import re

BRIDGE_FILE = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\utils\blas_fortran_bridge.c'

with open(BRIDGE_FILE, 'r', encoding='utf-8') as f:
    content = f.read()

original = content

# Pattern: line starting with 'void xxx_(' where xxx_ is NOT xxx_ref
# We match: start-of-line, 'void ', word chars, underscore, then '('
# Negative lookahead to skip _ref
def replace_fortran_void(m):
    line = m.group(0)
    # Skip if it's a _ref function
    if '_ref(' in line:
        return line
    # Skip if already has FBR_EXPORT
    return 'FBR_EXPORT ' + line

# Replace void x_( at line start (not already prefixed with FBR_EXPORT)
content = re.sub(r'^(?!FBR_EXPORT)void ([a-z]+_)\(', replace_fortran_void, content, flags=re.MULTILINE)

count = content.count('FBR_EXPORT void') - original.count('FBR_EXPORT void')
print(f'Added FBR_EXPORT to {count} Fortran-style functions')

with open(BRIDGE_FILE, 'w', encoding='utf-8') as f:
    f.write(content)

print('Done')
