"""
Add FBR_EXPORT to all LAPACK function definitions that are missing it.
Handles auxiliary, computational, and drivers subdirectories.
"""
import os
import re

BASE = os.path.dirname(os.path.abspath(__file__))
LAPACK_DIRS = [
    os.path.join(BASE, 'src', 'lapack', 'auxiliary'),
    os.path.join(BASE, 'src', 'lapack', 'computational'),
    os.path.join(BASE, 'src', 'lapack', 'drivers'),
]

# Patterns for function definitions at start of line (no FBR_EXPORT, no static/inline)
# Matches: possibly LAPACK_AUX, then return type, then function name, then (
FUNC_DEF = re.compile(
    r'^((?:LAPACK_AUX\s+)?)'          # Optional LAPACK_AUX macro
    r'((?:const\s+)?(?:void|int|float|double|long\s+int|long|size_t)\s+\*?\s*)'  # return type
    r'([a-zA-Z_][a-zA-Z0-9_]*)\s*\(', # function name + open paren
    re.MULTILINE
)

def needs_fix(path):
    """Return True if file has function definitions that need FBR_EXPORT."""
    with open(path, 'rb') as f:
        raw = f.read()
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    if 'FBR_EXPORT' in content:
        return False  # already has it, skip
    return True

def fix_file(path):
    """Add FBR_EXPORT to function definitions in a file."""
    with open(path, 'rb') as f:
        raw = f.read()
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    
    # Skip if already has FBR_EXPORT
    if 'FBR_EXPORT' in content:
        return False
    
    # Need to have fbr_export.h available
    has_blas_ref = 'blas_reference.h' in content
    has_fbr_export = 'fbr_export.h' in content
    
    # Add include if needed
    if not has_blas_ref and not has_fbr_export:
        # Find first #include and insert after
        lines = content.split('\n')
        new_lines = []
        added_include = False
        for line in lines:
            new_lines.append(line)
            if line.startswith('#include') and not added_include:
                new_lines.append('#include <fbr_export.h>')
                added_include = True
        if not added_include:
            # No includes at all, add at top
            new_lines = ['#include <fbr_export.h>'] + lines
        content = '\n'.join(new_lines)
    
    original_content = content
    
    # Now add FBR_EXPORT to function definitions
    # Process line by line to avoid mangling multi-line constructs
    lines = content.split('\n')
    new_lines = []
    modified = False
    
    for i, line in enumerate(lines):
        # Check if this line starts a function definition that needs FBR_EXPORT
        m = FUNC_DEF.match(line)
        if m:
            lapack_aux = m.group(1).strip()
            ret_type = m.group(2)
            func_name = m.group(3)
            
            # Skip static, inline keywords, or already has FBR_EXPORT
            if any(kw in line[:m.start(3)] for kw in ['static', 'inline', 'extern', 'FBR_EXPORT']):
                new_lines.append(line)
                continue
            
            # Skip preprocessor, comment lines, declarations (no body follows)
            # Only add if this looks like a definition (we trust the pattern)
            if lapack_aux:
                # Has LAPACK_AUX prefix: LAPACK_AUX FBR_EXPORT ...
                new_line = line[:m.start(2)] + 'FBR_EXPORT ' + line[m.start(2):]
            else:
                new_line = 'FBR_EXPORT ' + line
            
            new_lines.append(new_line)
            modified = True
        else:
            new_lines.append(line)
    
    if modified:
        new_content = '\n'.join(new_lines)
        with open(path, 'wb') as f:
            f.write(new_content.encode('utf-8'))
        return True
    return False

# Process all files
total_fixed = 0
for lapack_dir in LAPACK_DIRS:
    if not os.path.isdir(lapack_dir):
        print(f"SKIP (missing): {lapack_dir}")
        continue
    
    dir_fixed = 0
    for fname in os.listdir(lapack_dir):
        if not fname.endswith('.c'):
            continue
        fpath = os.path.join(lapack_dir, fname)
        if fix_file(fpath):
            dir_fixed += 1
    
    subdir = os.path.basename(lapack_dir)
    print(f"{subdir}: fixed {dir_fixed} files")
    total_fixed += dir_fixed

print(f"\nTotal files fixed: {total_fixed}")
