#!/usr/bin/env python3
"""Add UTILS_SOURCES glob and include it in ALL_SOURCES."""

cmake_path = r'C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\CMakeLists.txt'

with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

# 1. Add utils glob after the existing utils/constants.c-adjacent area.
#    We'll insert it just before set(ALL_SOURCES...
old1 = '# Combine all sources - BLAS stable and complete\n# LAPACK enabled: Custom complex math library in place\nset(ALL_SOURCES'
new1 = ('# Combine all sources - BLAS stable and complete\n'
        '# LAPACK enabled: Custom complex math library in place\n'
        'file(GLOB UTILS_SOURCES "src/utils/*.c")\n'
        'set(ALL_SOURCES')

# 2. Add ${UTILS_SOURCES} to ALL_SOURCES before ${MATH_EXT_SOURCES}
old2 = '    # Phase 2: Extended operations\n    ${MATH_EXT_SOURCES}'
new2 = '    ${UTILS_SOURCES}\n    # Phase 2: Extended operations\n    ${MATH_EXT_SOURCES}'

changed = False
if old1 in content:
    content = content.replace(old1, new1, 1)
    print("Inserted UTILS_SOURCES glob.")
    changed = True
else:
    print("ERROR: glob insertion point not found.")

if old2 in content:
    content = content.replace(old2, new2, 1)
    print("Added ${UTILS_SOURCES} to ALL_SOURCES.")
    changed = True
else:
    print("ERROR: ALL_SOURCES insertion point not found.")

if changed:
    with open(cmake_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(content)
    print("SUCCESS: written.")
