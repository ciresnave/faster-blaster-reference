#!/usr/bin/env python3
"""
Comprehensive compilation fix:
1. Add missing #include <blas_reference.h> for LAPACK_KERNEL
2. Add missing #include <complex.h> for complex functions
3. Find and report files with syntax errors
"""

import os
import re
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def check_includes(filepath):
    """Ensure file has proper includes"""
    with open(filepath, 'r') as f:
        content = f.read()
    
    changed = False
    lines = content.split('\n')
    
    # Find where to insert includes (after initial comments)
    insert_pos = 0
    in_comment = False
    for i, line in enumerate(lines):
        if line.strip().startswith('/*'):
            in_comment = True
        if in_comment and '*/' in line:
            insert_pos = i + 1
            in_comment = False
            break
        if not in_comment and line.strip() and not line.strip().startswith('//'):
            insert_pos = i
            break
    
    # Check for LAPACK_KERNEL usage
    if 'LAPACK_KERNEL' in content and '#include <blas_reference.h>' not in content:
        lines.insert(insert_pos, '#include <blas_reference.h>')
        insert_pos += 1
        changed = True
    
    # Check for complex functions
    filename = os.path.basename(filepath)
    if (filename.startswith(('c', 'z')) and
        any(func in content for func in ['cabsf', 'cabs', 'creal', 'cimag', 'conj', '_Complex'])):
        if '#include <complex.h>' not in content:
            lines.insert(insert_pos, '#include <complex.h>')
            changed = True
    
    if changed:
        content = '\n'.join(lines)
        with open(filepath, 'w') as f:
            f.write(content)
    
    return changed

def check_syntax_errors(filepath):
    """Check for obvious syntax errors"""
    with open(filepath, 'r') as f:
        content = f.read()
    
    errors = []
    
    # Check for unmatched braces
    open_braces = content.count('{')
    close_braces = content.count('}')
    if open_braces != close_braces:
        errors.append(f"Unmatched braces: {open_braces} open, {close_braces} close")
    
    # Check for lines starting with 'norm' (likely corrupted)
    if re.search(r'^\s*norm\s+', content, re.MULTILINE):
        errors.append("Line starting with 'norm' (likely corruption)")
    
    # Check for multiple consecutive closing braces
    if '}}\n}}' in content or '}}\n\n}}' in content:
        errors.append("Multiple consecutive closing braces (possible corruption)")
    
    return errors

def main():
    """Fix all files"""
    fixed_includes = []
    syntax_errors = []
    
    # Process all .c files
    for root, dirs, files in os.walk(BASE):
        for filename in files:
            if filename.endswith('.c'):
                filepath = os.path.join(root, filename)
                
                if check_includes(filepath):
                    fixed_includes.append(filepath)
                
                errors = check_syntax_errors(filepath)
                if errors:
                    syntax_errors.append((filepath, errors))
    
    print(f"Fixed includes in {len(fixed_includes)} files")
    
    if syntax_errors:
        print(f"\nFound {len(syntax_errors)} files with syntax errors:")
        for filepath, errors in syntax_errors[:20]:
            print(f"\n{os.path.basename(filepath)}:")
            for error in errors:
                print(f"  - {error}")

if __name__ == '__main__':
    main()

