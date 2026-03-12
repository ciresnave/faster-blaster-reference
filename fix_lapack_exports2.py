"""
Fix 2: Add FBR_EXPORT to LAPACK files using LAPACK_KERNEL macro.
Handles the pattern: LAPACK_KERNEL void func_(...) -> LAPACK_KERNEL FBR_EXPORT void func_(...)
Also handles plain void definitions without any leading macro.
"""
import os
import re

BASE = os.path.dirname(os.path.abspath(__file__))
LAPACK_DIRS = [
    os.path.join(BASE, 'src', 'lapack', 'auxiliary'),
    os.path.join(BASE, 'src', 'lapack', 'computational'),
    os.path.join(BASE, 'src', 'lapack', 'drivers'),
]

# Return type keywords
RETURN_TYPES = r'(?:const\s+)?(?:void|int|float|double|long\s+int|long|size_t)\s+\*?\s*'

# Pattern: LAPACK_KERNEL (or LAPACK_AUX) followed by return type and function name
# Also plain return type + function name at line start
FUNC_PATTERNS = [
    # LAPACK_KERNEL void func_(
    re.compile(r'^(LAPACK_KERNEL\s+)(' + RETURN_TYPES + r')([a-zA-Z_]\w*)\s*\(', re.MULTILINE),
    # LAPACK_AUX void func_( (in case any were missed)
    re.compile(r'^(LAPACK_AUX\s+)(' + RETURN_TYPES + r')([a-zA-Z_]\w*)\s*\(', re.MULTILINE),
    # plain void/float/double func_( at line start (no prior macro)
    re.compile(r'^(' + RETURN_TYPES + r')([a-zA-Z_]\w*)\s*\(', re.MULTILINE),
]

def fix_file(path):
    with open(path, 'rb') as f:
        raw = f.read()
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    
    if 'FBR_EXPORT' in content:
        return False
    
    # Need fbr_export.h in include chain
    has_include = 'blas_reference.h' in content or 'fbr_export.h' in content
    
    lines = content.split('\n')
    new_lines = list(lines)
    modified = False
    
    # Add include if needed
    if not has_include:
        for i, line in enumerate(new_lines):
            if line.startswith('#include'):
                new_lines.insert(i + 1, '#include <fbr_export.h>')
                modified = True
                break
        else:
            new_lines.insert(0, '#include <fbr_export.h>')
            modified = True
        # Rebuild content for the regex pass
        content = '\n'.join(new_lines)
        new_lines = list(content.split('\n'))
    
    # Process line by line to add FBR_EXPORT
    result_lines = []
    i = 0
    while i < len(new_lines):
        line = new_lines[i]
        
        # Skip lines that are already handled
        if 'FBR_EXPORT' in line or line.lstrip().startswith('//') or line.lstrip().startswith('/*') or line.lstrip().startswith('*'):
            result_lines.append(line)
            i += 1
            continue
        
        # Pattern 1 & 2: LAPACK_KERNEL/LAPACK_AUX void func_(
        macro_match = re.match(r'^(LAPACK_KERNEL|LAPACK_AUX)(\s+)(' + RETURN_TYPES + r')([a-zA-Z_]\w*\s*\()', line)
        if macro_match:
            macro = macro_match.group(1)
            sp = macro_match.group(2)
            rest = line[macro_match.start(3):]
            new_line = f"{macro}{sp}FBR_EXPORT {rest}"
            result_lines.append(new_line)
            modified = True
            i += 1
            continue
        
        # Pattern 3: Plain func def at line start (check it's not a keyword, cast, etc.)
        plain_match = re.match(r'^(' + RETURN_TYPES + r')([a-zA-Z_]\w*\s*\()', line)
        if plain_match:
            ret = plain_match.group(1)
            rest = line[plain_match.end(1):]
            # Only if not preceded by static/inline/extern/typedef
            prefix = line[:plain_match.start(1)].strip()
            if not prefix or prefix in ('', 'const'):
                new_line = f"FBR_EXPORT {line}"
                result_lines.append(new_line)
                modified = True
                i += 1
                continue
        
        result_lines.append(line)
        i += 1
    
    if modified:
        with open(path, 'wb') as f:
            f.write('\n'.join(result_lines).encode('utf-8'))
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
        content = open(fpath, 'rb').read().replace(b'\xef\xbb\xbf', b'').decode('utf-8', errors='replace')
        if 'FBR_EXPORT' not in content:
            if fix_file(fpath):
                dir_fixed += 1
                # print(f"  Fixed: {fname}")
    subdir = os.path.basename(lapack_dir)
    print(f"{subdir}: fixed {dir_fixed} files")
    total_fixed += dir_fixed

print(f"\nTotal newly fixed: {total_fixed}")
