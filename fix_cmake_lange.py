#!/usr/bin/env python3
"""
Three targeted fixes to CMakeLists.txt:
1. Remove gesv_ref.c from DRIVER exclusion (it contains cblas_sgesv etc.)
2. Add [sdcz]lange.c to AUX exclusion (aux lange.c defines conflicting slange_ref)
3. Add [sd]lange.c to COMP exclusion (comp lange stubs override real implementations)
"""

cmake_path = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\CMakeLists.txt'
with open(cmake_path, 'r', encoding='latin-1') as f:
    content = f.read()

original = content

# Fix 1: Remove gesv_ref from DRIVER exclusion
# The pattern starts with gesv_ref\.c$|getrf_ref\.c$...
# We need to find the actual string in the file
marker1 = '"gesv_ref\\.c$|getrf_ref\\.c$'
if marker1 in content:
    content = content.replace(marker1, '"getrf_ref\\.c$')
    print('Fix 1 OK: gesv_ref.c removed from DRIVER exclusion')
else:
    # Try with different slashes
    marker1b = '"gesv_ref\\\\.c$|getrf_ref\\\\.c$'
    if marker1b in content:
        content = content.replace(marker1b, '"getrf_ref\\\\.c$')
        print('Fix 1 OK (alt): gesv_ref.c removed from DRIVER exclusion')
    else:
        print('Fix 1 FAILED: Could not find pattern')
        # Print context around gesv
        idx = content.find('gesv_ref')
        if idx > 0:
            print(f'  Context: {repr(content[idx-5:idx+40])}')

# Fix 2: Add [sdcz]lange.c to AUX exclusion
# Looking for: missing_fortran_stubs\\.c$|[sdcz]lange_ref\\.c$|[sd]lansy_ref\\.c$
marker2 = 'missing_fortran_stubs\\.c$|[sdcz]lange_ref\\.c$|[sd]lansy_ref\\.c$'
if marker2 in content:
    content = content.replace(marker2,
        'missing_fortran_stubs\\.c$|[sdcz]lange_ref\\.c$|[sdcz]lange\\.c$|[sd]lansy_ref\\.c$')
    print('Fix 2 OK: [sdcz]lange.c added to AUX exclusion')
else:
    # Try with double backslashes
    marker2b = 'missing_fortran_stubs\\\\.c$|[sdcz]lange_ref\\\\.c$|[sd]lansy_ref\\\\.c$'
    if marker2b in content:
        content = content.replace(marker2b,
            'missing_fortran_stubs\\\\.c$|[sdcz]lange_ref\\\\.c$|[sdcz]lange\\\\.c$|[sd]lansy_ref\\\\.c$')
        print('Fix 2 OK (alt): [sdcz]lange.c added to AUX exclusion')
    else:
        print('Fix 2 FAILED: Could not find pattern')
        idx = content.find('lange_ref')
        if idx > 0:
            print(f'  Context: {repr(content[max(0,idx-30):idx+50])}')

# Fix 3: Add [sd]lange.c to COMP exclusion
# Looking for the start of COMP exclusion regex
marker3 = '[sdcz]potrf_ref\\.c$|[sdcz]potrs_ref\\.c$'
if marker3 in content:
    content = content.replace(marker3,
        '[sd]lange\\.c$|[sdcz]potrf_ref\\.c$|[sdcz]potrs_ref\\.c$')
    print('Fix 3 OK: [sd]lange.c added to COMP exclusion')
else:
    marker3b = '[sdcz]potrf_ref\\\\.c$|[sdcz]potrs_ref\\\\.c$'
    if marker3b in content:
        content = content.replace(marker3b,
            '[sd]lange\\\\.c$|[sdcz]potrf_ref\\\\.c$|[sdcz]potrs_ref\\\\.c$')
        print('Fix 3 OK (alt): [sd]lange.c added to COMP exclusion')
    else:
        print('Fix 3 FAILED: Could not find pattern')
        idx = content.find('potrf_ref')
        if idx > 0:
            print(f'  Context: {repr(content[max(0,idx-30):idx+50])}')

if content != original:
    with open(cmake_path, 'w', encoding='latin-1') as f:
        f.write(content)
    print('CMakeLists.txt written successfully')
else:
    print('WARNING: No changes made!')
