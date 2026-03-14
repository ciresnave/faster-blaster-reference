#!/usr/bin/env python3
"""Remove stale _ref declarations from blas_l1_reference.h"""
import re

with open('include/blas_l1_reference.h', 'r', encoding='utf-8') as f:
    content = f.read()

original = content

# Remove multi-line and single-line _ref declarations:
# Pattern: BLAS_L1_KERNEL <returntype> <name>_ref( ... );
# The declaration may span multiple lines.
removed = []
pattern = re.compile(
    r'BLAS_L1_KERNEL\s+[\w\s\*_]+?\b\w+_ref\s*\([^;]*\)\s*;',
    re.DOTALL
)

def replace_ref(m):
    removed.append(m.group(0).split('\n')[0][:60])
    return ''

content = pattern.sub(replace_ref, content)

# Clean up double blank lines
content = re.sub(r'\n{3,}', '\n\n', content)

with open('include/blas_l1_reference.h', 'w', encoding='utf-8', newline='\n') as f:
    f.write(content)

print(f'Removed {len(removed)} _ref declarations from blas_l1_reference.h')
for r in removed[:15]:
    print(' ', r)

# Verify
remaining = [l for l in content.split('\n')
             if re.search(r'\b\w+_ref\s*\(', l)
             and not l.strip().startswith('//')
             and not l.strip().startswith('*')]
print(f'Remaining _ref lines: {len(remaining)}')
for r in remaining[:10]:
    print(' ', r[:80])

