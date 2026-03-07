"""Add [sdcz]gesvd_ref\\.c$ to the DRIVER exclusion filter in CMakeLists.txt.

The SHARED DLL section has the big multi-pattern DRIVER exclusion at a later
occurrence than the simple early 'gbtrf_ref' one. We find it by anchoring on
the SHARED DLL comment marker, then locating driver/comp blocks after it.
"""

BS = chr(92)
BB = BS + BS  # double backslash, as it appears in the CMake file

cmake_path = 'CMakeLists.txt'
with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

# Anchor on the SHARED DLL section comment
shared_marker = 'SHARED DLL DUPLICATE'
shared_pos = content.find(shared_marker)
if shared_pos == -1:
    print('FAIL: SHARED DLL marker not found')
    exit(1)

# Within the SHARED DLL section, find the big DRIVER exclusion
driver_marker = 'list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX'
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'

driver_pos = content.find(driver_marker, shared_pos)
comp_pos = content.find(comp_marker, driver_pos)

if driver_pos == -1 or comp_pos == -1:
    print('FAIL: Could not find DRIVER or COMP block after SHARED DLL marker')
    exit(1)

block = content[driver_pos:comp_pos]
print('DRIVER block found, length:', len(block))
print('Block tail:', repr(block[-100:]))

old_tail = 'trtri_ref' + BB + '.c$|gbtrf_ref' + BB + '.c$")'
new_tail = 'trtri_ref' + BB + '.c$|gbtrf_ref' + BB + '.c$|[sdcz]gesvd_ref' + BB + '.c$")'

if old_tail in block:
    fixed_block = block.replace(old_tail, new_tail, 1)
    content = content[:driver_pos] + fixed_block + content[comp_pos:]
    with open(cmake_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print('SUCCESS: Added [sdcz]gesvd_ref\\.c$ to DRIVER exclusion')
else:
    print('FAIL: Expected tail not found')
    print('Looking for:', repr(old_tail))


