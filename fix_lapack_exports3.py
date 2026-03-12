"""
Fix 3: Per-line scan — add FBR_EXPORT to any LAPACK function definition
that doesn't have it, even in files that already have FBR_EXPORT elsewhere.

Targets ALL files in src/lapack/ subdirectories.
"""
import os
import re

BASE = os.path.dirname(os.path.abspath(__file__))
LAPACK_DIRS = [
    os.path.join(BASE, 'src', 'lapack', 'auxiliary'),
    os.path.join(BASE, 'src', 'lapack', 'computational'),
    os.path.join(BASE, 'src', 'lapack', 'drivers'),
]

RETURN_TYPES = r'(?:void|int|float|double|long)'

# Patterns that indicate a function definition line needing FBR_EXPORT
# 1. LAPACK_KERNEL void func_(
LAPACK_KERNEL_PAT = re.compile(
    r'^(LAPACK_KERNEL)(\s+)(' + RETURN_TYPES + r'\s+\*?\s*)([a-zA-Z_]\w*\s*\()')

# 2. LAPACK_AUX void func_(  (missed from first pass)
LAPACK_AUX_PAT = re.compile(
    r'^(LAPACK_AUX)(\s+)(' + RETURN_TYPES + r'\s+\*?\s*)([a-zA-Z_]\w*\s*\()')

def has_fbr_export_before(lines, line_idx):
    """Check if FBR_EXPORT already exists on the same line or nearby lines."""
    line = lines[line_idx]
    return 'FBR_EXPORT' in line

def fix_file(path):
    with open(path, 'rb') as f:
        raw = f.read()
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    
    lines = content.split('\n')
    new_lines = []
    modified = False
    
    # Ensure include is present
    has_include = 'blas_reference.h' in content or 'fbr_export.h' in content
    
    for i, line in enumerate(lines):
        if 'FBR_EXPORT' in line:
            new_lines.append(line)
            continue
        
        # Check LAPACK_KERNEL pattern
        m = LAPACK_KERNEL_PAT.match(line)
        if m:
            new_line = f"{m.group(1)}{m.group(2)}FBR_EXPORT {m.group(3)}{m.group(4)}{line[m.end():]}"
            new_lines.append(new_line)
            modified = True
            continue
        
        # Check LAPACK_AUX pattern
        m = LAPACK_AUX_PAT.match(line)
        if m:
            new_line = f"{m.group(1)}{m.group(2)}FBR_EXPORT {m.group(3)}{m.group(4)}{line[m.end():]}"
            new_lines.append(new_line)
            modified = True
            continue
        
        new_lines.append(line)
    
    if modified:
        # Ensure include is present
        if not has_include:
            for i, line in enumerate(new_lines):
                if line.startswith('#include'):
                    new_lines.insert(i + 1, '#include <fbr_export.h>')
                    break
            else:
                new_lines.insert(0, '#include <fbr_export.h>')
        
        with open(path, 'wb') as f:
            f.write('\n'.join(new_lines).encode('utf-8'))
        return True
    return False

total_fixed = 0
for lapack_dir in LAPACK_DIRS:
    if not os.path.isdir(lapack_dir):
        continue
    dir_fixed = 0
    for fname in sorted(os.listdir(lapack_dir)):
        if not fname.endswith('.c'):
            continue
        fpath = os.path.join(lapack_dir, fname)
        if fix_file(fpath):
            dir_fixed += 1
    subdir = os.path.basename(lapack_dir)
    print(f"{subdir}: fixed {dir_fixed} files")
    total_fixed += dir_fixed

print(f"\nTotal files fixed: {total_fixed}")
