#!/usr/bin/env python3
"""Add necessary includes to computational files that need them."""

from pathlib import Path

comp_dir = Path(r'c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\computational')

for c_file in sorted(comp_dir.glob('*.c')):
    content = c_file.read_text(encoding='utf-8', errors='ignore')
    
    # Check what includes are needed
    needs_math = 'fabs' in content or 'sqrt' in content
    needs_stdlib = 'malloc' in content or 'free' in content
    needs_string = 'memset' in content or 'strcmp' in content
    
    if not needs_math and not needs_stdlib and not needs_string:
        continue
    
    # Check what's already included
    has_math = '#include <math.h>' in content
    has_stdlib = '#include <stdlib.h>' in content
    has_string = '#include <string.h>' in content
    
    includes_to_add = []
    if needs_math and not has_math:
        includes_to_add.append('#include <math.h>')
    if needs_stdlib and not has_stdlib:
        includes_to_add.append('#include <stdlib.h>')
    if needs_string and not has_string:
        includes_to_add.append('#include <string.h>')
    
    if not includes_to_add:
        continue
    
    # Add includes after the first comment block if it exists
    if content.startswith('/*'):
        end_comment = content.find('*/')
        if end_comment != -1:
            insert_pos = end_comment + 2
            # Skip to next newline
            while insert_pos < len(content) and content[insert_pos] != '\n':
                insert_pos += 1
            if insert_pos < len(content):
                insert_pos += 1  # Skip the newline itself
            # Insert all needed includes
            new_includes = '\n'.join(includes_to_add) + '\n'
            new_content = content[:insert_pos] + new_includes + content[insert_pos:]
            c_file.write_text(new_content, encoding='utf-8')
            print(f"Fixed: {c_file.name}")
    else:
        # Add at the very top
        new_includes = '\n'.join(includes_to_add) + '\n'
        new_content = new_includes + content
        c_file.write_text(new_content, encoding='utf-8')
        print(f"Fixed: {c_file.name}")

print("\nDone!")
