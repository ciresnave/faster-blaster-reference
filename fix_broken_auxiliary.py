#!/usr/bin/env python3
"""
Fix corrupted auxiliary files with broken include statements.
Issues:
1. Backslash line continuations breaking includes
2. LAPACK_AUX appearing as text in wrong places
3. Malformed comment/include blocks
"""

import re
import sys
from pathlib import Path

def fix_auxiliary_file(filepath):
    """Fix a single corrupted auxiliary file."""
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            content = f.read()
        
        original = content
        
        # Pattern 1: Fix broken includes with backslash continuations
        # Example: /* comment */ #include<        \
        #          LAPACK_AUX
        #              math.h> void
        # Should be: /* comment */
        #            #include <math.h>
        #            LAPACK_AUX void
        
        # Remove backslash continuations in includes
        content = re.sub(r'#include<\s*\\\s+LAPACK_AUX\s+(\w+\.h)>', r'#include <\1>', content)
        
        # Pattern 2: Fix includes split across lines with LAPACK_AUX embedded
        # #include<string.h> #include<math.h> void zgehrd_(
        # LAPACK_AUX
        #    int *n, ...
        # Should separate them properly
        content = re.sub(r'#include<([^>]+)>\s+#include<([^>]+)>\s+void\s+(\w+)_\(\s*LAPACK_AUX',
                        r'#include <\1>\n#include <\2>\nLAPACK_AUX void \3_(', content)
        
        # Pattern 3: More general broken include cleanup
        # /* comment */ #include< ... \ LAPACK_AUX ... > 
        content = re.sub(r'/\*[^*]*\*/\s*#include<\s*\\[^>]*LAPACK_AUX[^>]*>',
                        '/* Fixed include */\n#include <math.h>\n#include <string.h>', content)
        
        # Pattern 4: LAPACK_AUX appearing before function name incorrectly
        # Make sure LAPACK_AUX is on the same line as the function declaration
        content = re.sub(r'(\w+\.h)>\s+void\s+\\\s*LAPACK_AUX\s+(\w+)_\(',
                        r'\1>\nLAPACK_AUX void \2_(', content)
        
        # Only write if we made changes
        if content != original:
            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(content)
            return True
        return False
        
    except Exception as e:
        print(f"Error processing {filepath}: {e}", file=sys.stderr)
        return False

def main():
    aux_dir = Path("src/lapack/auxiliary")
    if not aux_dir.exists():
        print("Error: auxiliary directory not found", file=sys.stderr)
        return 1
    
    # List of known corrupted files
    corrupted = [
        "zbcon.c", "zgbequ.c", "zgebak.c", "zgebal.c", "zgecon.c",
        "zgehrd.c", "zgycon.c", "zlanbs.c", "zlancb.c", "zlannb.c",
        "zlarnt.c", "znstb.c", "zpcon.c", "zpertb.c", "zprec.c",
        "zptcon.c", "zrcond.c", "zsymmx.c", "zsyrkx.c", "ztbcon.c",
        "ztbmv2.c", "ztpcon.c", "ztrcon.c", "ztrsm_ex.c"
    ]
    
    fixed = 0
    for filename in corrupted:
        filepath = aux_dir / filename
        if filepath.exists():
            if fix_auxiliary_file(filepath):
                print(f"Fixed: {filename}")
                fixed += 1
        else:
            print(f"Not found: {filename}", file=sys.stderr)
    
    print(f"\nFixed {fixed}/{len(corrupted)} files")
    return 0

if __name__ == "__main__":
    sys.exit(main())
