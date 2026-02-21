#!/usr/bin/env python3
"""Fix immediate compilation issues:
1. Add missing #include <stddef.h> for NULL
2. Fix void* pointer usage in complex operations
3. Add trailing newlines
"""

import os
import re
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def fix_null_include(filepath):
    """Add #include <stddef.h> if NULL is used without it"""
    with open(filepath, 'r') as f:
        content = f.read()
    
    if 'NULL' in content and '#include <stddef.h>' not in content:
        # Add after first comment block
        lines = content.split('\n')
        insert_pos = 0
        for i, line in enumerate(lines):
            if line.strip().startswith('/*'):
                # Find end of comment
                for j in range(i, len(lines)):
                    if '*/' in lines[j]:
                        insert_pos = j + 1
                        break
                break
        
        lines.insert(insert_pos, '#include <stddef.h>')
        content = '\n'.join(lines)
        
        with open(filepath, 'w') as f:
            f.write(content)
        return True
    return False

def fix_trailing_newline(filepath):
    """Ensure file ends with newline"""
    with open(filepath, 'rb') as f:
        content = f.read()
    
    if content and content[-1:] != b'\n':
        with open(filepath, 'ab') as f:
            f.write(b'\n')
        return True
    return False

def fix_complex_void_pointers(filepath):
    """Fix void* usage in complex operations - these need proper types"""
    filename = os.path.basename(filepath)
    if not filename.startswith(('c', 'z')):  # Only complex operations
        return False
    
    with open(filepath, 'r') as f:
        content = f.read()
    
    changed = False
    
    # Check if this is cgbtrf - it needs complex float
    if 'cgbtrf' in filename:
        if 'void *ab' in content:
            content = content.replace('void *ab', 'float _Complex *ab')
            content = content.replace('cabs(ab[', 'cabsf(ab[')  # Use cabsf for float complex
            changed = True
    elif 'zgbtrf' in filename:
        if 'void *ab' in content:
            content = content.replace('void *ab', 'double _Complex *ab')
            changed = True
    
    if changed:
        with open(filepath, 'w') as f:
            f.write(content)
    
    return changed

def main():
    """Fix all compilation issues"""
    fixed_null = []
    fixed_newline = []
    fixed_void = []
    
    # Process all .c files
    for root, dirs, files in os.walk(BASE):
        for filename in files:
            if filename.endswith('.c'):
                filepath = os.path.join(root, filename)
                
                if fix_null_include(filepath):
                    fixed_null.append(filepath)
                
                if fix_trailing_newline(filepath):
                    fixed_newline.append(filepath)
                
                if fix_complex_void_pointers(filepath):
                    fixed_void.append(filepath)
    
    print(f"Fixed NULL includes in {len(fixed_null)} files")
    print(f"Fixed trailing newlines in {len(fixed_newline)} files")
    print(f"Fixed void* pointers in {len(fixed_void)} files")
    
    if fixed_null:
        print("\nFiles with NULL fixed:")
        for f in fixed_null[:10]:
            print(f"  {os.path.basename(f)}")
    
    if fixed_void:
        print("\nFiles with void* fixed:")
        for f in fixed_void:
            print(f"  {os.path.basename(f)}")

if __name__ == '__main__':
    main()

