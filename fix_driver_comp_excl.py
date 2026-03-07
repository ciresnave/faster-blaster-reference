"""
Fix the CMakeLists.txt DRIVER and COMP exclusion blocks:
1. Restore DRIVER exclusion: change back from plain .c to _ref.c patterns
2. Fix COMP exclusion: revert 6 patterns that caused new duplicates back to _ref.c
3. Add pbtrf/pptrf to COMP exclusion to fix posv_pbsv_ppsv_impl.c duplicates
"""
import re

cmake_path = 'CMakeLists.txt'
with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

original = content

# ── 1. Restore DRIVER exclusion (corrupted by global-replace in previous script) ────────────
# Pattern: find the main DRIVER exclusion block and restore the _ref.c patterns
OLD_DRIVER = '''\
list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX
    "[cz]gesv\\\\.c$|getrf\\\\.c$|getri\\\\.c$|gerfs_ref\\\\.c$|geev_ref\\\\.c$|\\
gebrd_ref\\\\.c$|geqrf\\\\.c$|gecon_ref\\\\.c$|banded_linear_drivers_ref\\\\.c$|\\
condition_estimation_ref\\\\.c$|eigenvalue_refinement_ref\\\\.c$|gbsvx_ref\\\\.c$|\\
householder_givens_ref\\\\.c$|iterative_refinement_ref\\\\.c$|lansy_lanhd_ref\\\\.c$|\\
missing_stubs\\\\.c$|extra_precise_stubs\\\\.c$|orgqr\\\\.c$|ormqr\\\\.c$|\\
pocon_ref\\\\.c$|potrf\\\\.c$|potri\\\\.c$|qr_householder_ref\\\\.c$|\\
stev_ref\\\\.c$|syev\\\\.c$|sysv_ref\\\\.c$|sytri_ref\\\\.c$|\\
tridiagonal_eigen_ref\\\\.c$|trtri_ref\\\\.c$|gbtrf_ref\\\\.c$")'''

NEW_DRIVER = '''\
list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX
    "[cz]gesv\\\\.c$|getrf_ref\\\\.c$|getri_ref\\\\.c$|gerfs_ref\\\\.c$|geev_ref\\\\.c$|\\
gebrd_ref\\\\.c$|geqrf_ref\\\\.c$|gecon_ref\\\\.c$|banded_linear_drivers_ref\\\\.c$|\\
condition_estimation_ref\\\\.c$|eigenvalue_refinement_ref\\\\.c$|gbsvx_ref\\\\.c$|\\
householder_givens_ref\\\\.c$|iterative_refinement_ref\\\\.c$|lansy_lanhd_ref\\\\.c$|\\
missing_stubs\\\\.c$|extra_precise_stubs\\\\.c$|orgqr_ref\\\\.c$|ormqr_ref\\\\.c$|\\
pocon_ref\\\\.c$|potrf_ref\\\\.c$|potri_ref\\\\.c$|qr_householder_ref\\\\.c$|\\
stev_ref\\\\.c$|syev_ref\\\\.c$|sysv_ref\\\\.c$|sytri_ref\\\\.c$|\\
tridiagonal_eigen_ref\\\\.c$|trtri_ref\\\\.c$|gbtrf_ref\\\\.c$")'''

# Use regex to find the block (handles line ending variations)
# Build a regex that matches the current (corrupted) DRIVER block
driver_pattern = re.compile(
    r'list\(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX\s+"[^"]*?getrf\\.c\$[^"]*?gbtrf_ref\\.c\$"\)',
    re.DOTALL
)
m = driver_pattern.search(content)
if m:
    content = content[:m.start()] + NEW_DRIVER + content[m.end():]
    print("Fix 1 OK: Restored DRIVER exclusion block")
else:
    print("Fix 1 FAIL: Could not find corrupted DRIVER block (may already be fixed)")
    # Show what we find
    for line in content.split('\n'):
        if 'FILTER LAPACK_DRIVER_SOURCES' in line and 'EXCLUDE' in line:
            print("  Found:", line[:80])

# ── 2. Fix COMP exclusion: revert 6 groups back to _ref.c and add pbtrf/pptrf ───────────────
OLD_COMP = '''\
list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX
    "[sd]lange\\\\.c$|[sd]gesvx\\\\.c$|[cz]gbmv\\\\.c$|[sdcz]potrf\\\\.c$|[sdcz]potrs\\\\.c$|[sdcz]potri\\\\.c$|\\
[sdcz]getrf\\\\.c$|[sdcz]getri\\\\.c$|[sdcz]getrs\\\\.c$|\\
[sdcz]geqrf\\\\.c$|[sdcz]geqp3\\\\.c$|[sdcz]gerqf\\\\.c$|\\
[sdcz]ungqr\\\\.c$|[sd]orgqr\\\\.c$|orgqr\\\\.c$|\\
[sdcz]unmqr\\\\.c$|[sd]ormqr\\\\.c$|ormqr\\\\.c$|\\
[cz]heev\\\\.c$|[sd]syev\\\\.c$")'''

NEW_COMP = '''\
list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX
    "[sd]lange\\\\.c$|[sd]gesvx\\\\.c$|[cz]gbmv\\\\.c$|[sdcz]potrf\\\\.c$|[sdcz]potrs\\\\.c$|[sdcz]potri\\\\.c$|\\
[sdcz]getrf\\\\.c$|[sdcz]getri\\\\.c$|[sdcz]getrs\\\\.c$|\\
[sdcz]geqrf\\\\.c$|[sdcz]geqp3\\\\.c$|[sdcz]gerqf\\\\.c$|\\
[sdcz]ungqr_ref\\\\.c$|[sd]orgqr_ref\\\\.c$|orgqr_ref\\\\.c$|\\
[sdcz]unmqr_ref\\\\.c$|[sd]ormqr_ref\\\\.c$|ormqr_ref\\\\.c$|\\
[cz]heev_ref\\\\.c$|[sd]syev_ref\\\\.c$|[sdcz]pbtrf\\\\.c$|[sdcz]pptrf\\\\.c$")'''

comp_pattern = re.compile(
    r'list\(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX\s+"[^"]*?\[cz\]heev[^"]*?"\)',
    re.DOTALL
)
m2 = comp_pattern.search(content)
if m2:
    content = content[:m2.start()] + NEW_COMP + content[m2.end():]
    print("Fix 2 OK: Revert 6 COMP patterns + add pbtrf/pptrf exclusions")
else:
    print("Fix 2 FAIL: Could not find COMP exclusion block with heev pattern")
    for line in content.split('\n'):
        if 'FILTER LAPACK_COMP_SOURCES' in line and 'EXCLUDE' in line:
            print("  Found:", line[:80])

# ── Save ─────────────────────────────────────────────────────────────────────────────────────
if content != original:
    with open(cmake_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print("CMakeLists.txt updated.")
else:
    print("No changes made.")
