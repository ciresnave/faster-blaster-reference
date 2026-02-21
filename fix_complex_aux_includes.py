#!/usr/bin/env python3
"""Fix complex auxiliary files - move includes out of comment blocks"""

import os
import re
from pathlib import Path

aux_dir = Path(r"C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\auxiliary")

# Pattern to match includes inside comment blocks
pattern = r"(\s*/\*\*.*?)#include\s+[<\"]blas_reference\.h[>\"].*?(\*\s*/)"

fixed_count = 0

for file_path in sorted(aux_dir.glob("[cz]*.c")):
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
    
    # Check if file has the problematic pattern
    if re.search(pattern, content, re.DOTALL):
        # Remove includes from inside comment blocks
        content = re.sub(r"#include\s+[<\"]blas_reference\.h[>\"]\n", "", content)
        content = re.sub(r"#include\s+[<\"]blas_complex\.h[>\"]\n", "", content)
        
        # Add include after the first comment block
        if content.startswith("/**"):
            # Find the end of the first doc comment
            end_comment = content.find("*/")
            if end_comment != -1:
                # Insert include after comment
                insert_pos = end_comment + 2
                # Skip whitespace/newlines
                while insert_pos < len(content) and content[insert_pos] in ' \n':
                    insert_pos += 1
                content = content[:insert_pos] + "\n#include <blas_reference.h>\n" + content[insert_pos:]
        
        with open(file_path, 'w', encoding='utf-8') as f:
            f.write(content)
        
        fixed_count += 1
        print(f"Fixed: {file_path.name}")

print(f"\nTotal fixed: {fixed_count}")

