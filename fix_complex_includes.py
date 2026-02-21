#!/usr/bin/env python3
"""Auto-fix missing #include <complex.h> in LAPACK driver files."""

import os
import re
from pathlib import Path

def fix_complex_includes():
    """Add #include <complex.h> to files that use complex functions."""
    driver_dir = Path("src/lapack/drivers")
    fixed_count = 0
    
    # Files that use complex functions
    complex_using = [
        "cbdsdc", "cgbsv", "cgbsvx", "cgees", "cgeesx", "cgeev", "cgeevx",
        "cgels", "cgelsd", "cgelss", "cgelsy", "cgesdd", "cgesv", "cgesvd",
        "cgesvx", "cgges", "cggesx", "cggev", "cggevx", "cggglm", "cgglse",
        "cggsvd", "cgtsv", "cgtsvx", "chbev", "chbevd", "chbevx", "chbgv",
        "chbgvd", "chbgvx", "cheev", "cheevd", "cheevr", "cheevx", "chegv",
        "chegvd", "chegvx", "chesv", "chesvx", "chpev", "chpevd", "chpevx",
        "chpgv", "chpgvd", "chpgvx", "chpsv", "chpsvx", "clange_ref", "cpbsv",
        "cpbsvx", "cposv", "cposvx", "cppsv", "cppsvx", "cptsv", "cptsvx",
        "cspsv", "cspsvx", "csteqr", "csygv", "csygvd", "csygvx", "csysv",
        "csysvx", "lacn2_ref", "lansy_lanhd_ref", "lantr_ref",
        "zbdsdc", "zgbsv", "zgbsvx", "zgees", "zgeesx", "zgeev", "zgeevx",
        "zgels", "zgelsd", "zgelss", "zgelsy", "zgesdd", "zgesv", "zgesvd",
        "zgesvx", "zgges", "zggesx", "zggev", "zggevx", "zggglm", "zgglse",
        "zggsvd", "zgtsv", "zgtsvx", "zhbev", "zhbevd", "zhbevx", "zhbgv",
        "zhbgvd", "zhbgvx", "zheev", "zheevd", "zheevr", "zheevx", "zhegv",
        "zhegvd", "zhegvx", "zhesv", "zhesvx", "zhpev", "zhpevd", "zhpevx",
        "zhpgv", "zhpgvd", "zhpgvx", "zhpsv", "zhpsvx", "zlange_ref", "zpbsv",
        "zpbsvx", "zposv", "zposvx", "zppsv", "zppsvx", "zptsv", "zptsvx",
        "zspsv", "zspsvx", "zsteqr", "zsygv", "zsygvd", "zsygvx", "zsysv",
        "zspsvx", "zsteqr", "zsygv", "zsygvd", "zsygvx", "zsysv", "zstandd",
    ]
    
    for base_name in complex_using:
        c_file = driver_dir / f"{base_name}.c"
        if not c_file.exists():
            continue
            
        with open(c_file, 'r') as f:
            content = f.read()
        
        # Check if it already has complex.h
        if '#include <complex.h>' in content:
            continue
        
        lines = content.split('\n')
        
        # Find the first #include and add complex.h after it
        new_lines = []
        complex_added = False
        
        for i, line in enumerate(lines):
            new_lines.append(line)
            
            # Add #include <complex.h> after first #include, if not already there
            if not complex_added and line.startswith('#include'):
                # Check if next line is also an include or blank
                if i + 1 < len(lines):
                    next_line = lines[i + 1]
                    if not next_line.strip().startswith('#include'):
                        new_lines.insert(len(new_lines), '#include <complex.h>')
                        complex_added = True
                        print(f"✅ Fixed: {base_name}.c")
                        fixed_count += 1
        
        if complex_added:
            with open(c_file, 'w') as f:
                f.write('\n'.join(new_lines))
    
    print(f"\n✅ Total files fixed: {fixed_count}")

if __name__ == '__main__':
    os.chdir("c:\\Users\\cires\\OneDrive\\Documents\\projects\\faster-blaster-reference")
    fix_complex_includes()

