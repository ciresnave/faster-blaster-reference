"""
Fix 4: Find all plain function definitions at line start in LAPACK files
that don't have FBR_EXPORT. Targets Fortran-convention (trailing _) and
cblas_ prefix functions specifically.

This handles files that already have FBR_EXPORT elsewhere (so previous
scripts skipped them).
"""
import os
import re

BASE = os.path.dirname(os.path.abspath(__file__))

LAPACK_DIRS = [
    os.path.join(BASE, 'src', 'lapack', 'auxiliary'),
    os.path.join(BASE, 'src', 'lapack', 'computational'),
    os.path.join(BASE, 'src', 'lapack', 'drivers'),
]

# Pattern for function definitions at line start:
# void/int/float/double func_( where func ends with _ (Fortran convention)
# OR cblas_func(
FORTRAN_FUNC = re.compile(
    r'^((?:const\s+)?(?:void|int|float|double|long)\s+\*?)([a-zA-Z_]\w+_)\s*\(',
)
CBLAS_FUNC = re.compile(
    r'^((?:const\s+)?(?:void|int|float|double|long)\s+\*?)(cblas_[a-zA-Z_]\w*)\s*\(',
)

def fix_file(path):
    with open(path, 'rb') as f:
        raw = f.read()
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    
    # Need include for FBR_EXPORT
    has_include = 'blas_reference.h' in content or 'fbr_export.h' in content
    
    lines = content.split('\n')
    new_lines = []
    modified = False
    
    for i, line in enumerate(lines):
        # Already has FBR_EXPORT on this line? Skip
        if 'FBR_EXPORT' in line:
            new_lines.append(line)
            continue
        
        # Skip comment/preprocessor lines
        stripped = line.lstrip()
        if stripped.startswith('//') or stripped.startswith('/*') or stripped.startswith('*') or stripped.startswith('#'):
            new_lines.append(line)
            continue
        
        # Skip static, inline, extern, typedef
        if any(line.startswith(kw) for kw in ('static ', 'inline ', 'extern ', 'typedef ')):
            new_lines.append(line)
            continue
        
        # Check for Fortran-convention functions (trailing _)
        m = FORTRAN_FUNC.match(line)
        if m and not line.startswith('\t') and not line.startswith(' '):
            func_name = m.group(2)
            # Only match if this looks like it's at the top level (not a cast or similar)
            new_lines.append('FBR_EXPORT ' + line)
            modified = True
            continue
        
        # Check for cblas_ functions
        m = CBLAS_FUNC.match(line)
        if m and not line.startswith('\t') and not line.startswith(' '):
            new_lines.append('FBR_EXPORT ' + line)
            modified = True
            continue
        
        new_lines.append(line)
    
    if modified:
        new_content = '\n'.join(new_lines)
        # Add include if needed
        if not has_include:
            lines2 = new_content.split('\n')
            for i, line in enumerate(lines2):
                if line.startswith('#include'):
                    lines2.insert(i + 1, '#include <fbr_export.h>')
                    break
            else:
                lines2.insert(0, '#include <fbr_export.h>')
            new_content = '\n'.join(lines2)
        
        with open(path, 'wb') as f:
            f.write(new_content.encode('utf-8'))
        return True
    return False

total_fixed = 0
total_changes = 0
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
