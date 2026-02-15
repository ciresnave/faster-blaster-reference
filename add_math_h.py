#!/usr/bin/env python3
"""Add necessary includes (#include <math.h>, <stdlib.h>, <string.h>) to computational files."""

from pathlib import Path
import re

comp_dir = Path(r'c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\computational')

for c_file in comp_dir.glob('*.c'):
    content = c_file.read_text(encoding='utf-8', errors='ignore')
    
    # Check what includes are needed
    needs_math = 'fabs' in content or 'sqrt' in content
    needs_stdlib = 'malloc' in content or 'free' in content
    needs_string = 'memset' in content or 'strcmp' in content
    
    if not needs_math and not needs_stdlib and not needs_string:
        continue
    
    # Add math.h after the first comment or at the top
    if content.startswith('/*'):
        # Find end of first comment block
        end_comment = content.find('*/')
        if end_comment != -1:
            insert_pos = end_comment + 2
            # Skip to next non-whitespace
            while insert_pos < len(content) and content[insert_pos] in ' \t\n':
                if content[insert_pos] == '\n':
                    insert_pos += 1
                    break
                insert_pos += 1
            # Insert math.h
            new_content = content[:insert_pos] + '#include <math.h>\n' + content[insert_pos:]
            c_file.write_text(new_content, encoding='utf-8')
            print(f"Fixed: {c_file.name}")
    else:
        # Add at the very top
        new_content = '#include <math.h>\n' + content
        c_file.write_text(new_content, encoding='utf-8')
        print(f"Fixed: {c_file.name}")

print("Done!")
