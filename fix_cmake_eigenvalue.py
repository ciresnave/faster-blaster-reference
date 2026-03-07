"""
Fix CMakeLists.txt to:
1. Add file(GLOB LAPACK_EIGEN_SOURCES "src/lapack/eigenvalue/*.c") after existing LAPACK globs
2. Add ${LAPACK_EIGEN_SOURCES} to ALL_SOURCES
3. Flip COMP exclusion: exclude plain .c instead of _ref.c
   (cpotrf_ref.c defines BOTH cpotrf_ AND cpotrf_ref; cpotrf.c defines only cpotrf_)
"""
import re

cmake_path = 'CMakeLists.txt'
with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

original = content

# ── 1. Add LAPACK_EIGEN_SOURCES glob right after the existing LAPACK_AUX_SOURCES glob ────────
EIGEN_GLOB = 'file(GLOB LAPACK_EIGEN_SOURCES "src/lapack/eigenvalue/*.c")\n'
AUX_GLOB_LINE = 'file(GLOB LAPACK_AUX_SOURCES "src/lapack/auxiliary/*.c")\n'

if 'LAPACK_EIGEN_SOURCES' not in content:
    if AUX_GLOB_LINE in content:
        content = content.replace(AUX_GLOB_LINE, AUX_GLOB_LINE + EIGEN_GLOB, 1)
        print("Fix 1 OK: Added LAPACK_EIGEN_SOURCES glob after LAPACK_AUX_SOURCES")
    else:
        print("Fix 1 FAIL: Could not find LAPACK_AUX_SOURCES glob line")
else:
    print("Fix 1 SKIP: LAPACK_EIGEN_SOURCES already in CMakeLists")

# ── 2. Add ${LAPACK_EIGEN_SOURCES} to ALL_SOURCES right after LAPACK_AUX_SOURCES ─────────────
# Look for the pattern where LAPACK_AUX_SOURCES appears in the set(ALL_SOURCES ...) block
AUX_IN_SOURCES = '    ${LAPACK_AUX_SOURCES}\n'
EIGEN_IN_SOURCES = '    ${LAPACK_EIGEN_SOURCES}\n'

if '${LAPACK_EIGEN_SOURCES}' not in content:
    if AUX_IN_SOURCES in content:
        content = content.replace(AUX_IN_SOURCES, AUX_IN_SOURCES + EIGEN_IN_SOURCES, 1)
        print("Fix 2 OK: Added ${LAPACK_EIGEN_SOURCES} to ALL_SOURCES")
    else:
        print("Fix 2 FAIL: Could not find ${LAPACK_AUX_SOURCES} in ALL_SOURCES block")
else:
    print("Fix 2 SKIP: ${LAPACK_EIGEN_SOURCES} already in CMakeLists")

# ── 3. Flip COMP exclusion: change _ref.c patterns to plain .c patterns ──────────────────────
# The current exclusion excludes the _ref.c files (removing cpotrf_ref etc.)
# but the _ref.c files are the ONLY source of cpotrf_ref symbols.
# cpotrf.c defines only cpotrf_  (plain Fortran wrapper — a subset)
# cpotrf_ref.c defines cpotrf_ref + cpotrf_  (full implementation)
# Fix: exclude the plain .c instead of _ref.c
comp_patterns_to_flip = [
    ('potrf_ref\\\\.c\\$',  'potrf\\\\.c\\$'),
    ('potrs_ref\\\\.c\\$',  'potrs\\\\.c\\$'),
    ('potri_ref\\\\.c\\$',  'potri\\\\.c\\$'),
    ('getrf_ref\\\\.c\\$',  'getrf\\\\.c\\$'),
    ('getri_ref\\\\.c\\$',  'getri\\\\.c\\$'),
    ('getrs_ref\\\\.c\\$',  'getrs\\\\.c\\$'),
    ('geqrf_ref\\\\.c\\$',  'geqrf\\\\.c\\$'),
    ('geqp3_ref\\\\.c\\$',  'geqp3\\\\.c\\$'),
    ('gerqf_ref\\\\.c\\$',  'gerqf\\\\.c\\$'),
    ('ungqr_ref\\\\.c\\$',  'ungqr\\\\.c\\$'),
    ('orgqr_ref\\\\.c\\$',  'orgqr\\\\.c\\$'),
    ('unmqr_ref\\\\.c\\$',  'unmqr\\\\.c\\$'),
    ('ormqr_ref\\\\.c\\$',  'ormqr\\\\.c\\$'),
    ('heev_ref\\\\.c\\$',   'heev\\\\.c\\$'),
    ('syev_ref\\\\.c\\$',   'syev\\\\.c\\$'),
]
# The pattern group we're looking for in the COMP exclusion block
# current regex literal in file: e.g.  [sdcz]potrf_ref\.c$
# We work on real strings (file content, where \\ in cmake = literal \):
comp_flips = [
    (r'potrf_ref\\.c$',  r'potrf\\.c$'),
    (r'potrs_ref\\.c$',  r'potrs\\.c$'),
    (r'potri_ref\\.c$',  r'potri\\.c$'),
    (r'getrf_ref\\.c$',  r'getrf\\.c$'),
    (r'getri_ref\\.c$',  r'getri\\.c$'),
    (r'getrs_ref\\.c$',  r'getrs\\.c$'),
    (r'geqrf_ref\\.c$',  r'geqrf\\.c$'),
    (r'geqp3_ref\\.c$',  r'geqp3\\.c$'),
    (r'gerqf_ref\\.c$',  r'gerqf\\.c$'),
    (r'ungqr_ref\\.c$',  r'ungqr\\.c$'),
    (r'orgqr_ref\\.c$',  r'orgqr\\.c$'),
    (r'unmqr_ref\\.c$',  r'unmqr\\.c$'),
    (r'ormqr_ref\\.c$',  r'ormqr\\.c$'),
    (r'heev_ref\\.c$',   r'heev\\.c$'),
    (r'syev_ref\\.c$',   r'syev\\.c$'),
]

flipped = 0
for old, new in comp_flips:
    if old in content:
        content = content.replace(old, new)
        flipped += 1
    else:
        print(f"  WARN: pattern not found: {old}")

if flipped:
    print(f"Fix 3 OK: Flipped {flipped} COMP exclusion patterns from _ref.c to plain .c")
else:
    print("Fix 3 SKIP: No patterns to flip (already done or not found)")

# ── Save ─────────────────────────────────────────────────────────────────────────────────────
if content != original:
    with open(cmake_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print("CMakeLists.txt updated.")
else:
    print("No changes needed.")
