#!/usr/bin/env python3
"""Fix CMakeLists.txt to re-enable LAPACK with surgical _ref.c exclusions."""

import sys

cmake_path = r'C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\CMakeLists.txt'

old_block = r"""# BLAS Level 2: zsymv_ref.c conflicts with zsymv.c (also defines zsymv_ref)
list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "zsymv_ref\\.c")
#
# Exclude ALL LAPACK layers — BLAS-only DLL, no duplicate/undefined issues
set(LAPACK_DRIVER_SOURCES "")
set(LAPACK_COMP_SOURCES "")
set(LAPACK_AUX_SOURCES "")
# ScaLAPACK: calls BLAS via Fortran names (sgemm_, dswap_...) not defined in DLL
# Also scalapack_no_underscore_aliases.c duplicates scalapack_reference.c
set(SCALAPACK_SOURCES "")
# Unified GEMM: gemm_unified.c calls sgemm_/dgemm_/cgemm_/zgemm_ Fortran-style
list(FILTER UNIFIED_SOURCES EXCLUDE REGEX "gemm_unified\\.c")"""

new_block = r"""# BLAS Level 2: zsymv_ref.c and csymv_ref.c conflict with per-precision files
list(FILTER BLAS_L2_SOURCES EXCLUDE REGEX "zsymv_ref\\.c|csymv_ref\\.c")

# LAPACK DUPLICATE EXCLUSIONS: Remove _ref.c consolidation files that duplicate
# the per-precision .c files already included via GLOB patterns.
list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX
    "gesv_ref\\.c$|getrf_ref\\.c$|getri_ref\\.c$|gerfs_ref\\.c$|geev_ref\\.c$|\
gebrd_ref\\.c$|geqrf_ref\\.c$|gecon_ref\\.c$|banded_linear_drivers_ref\\.c$|\
condition_estimation_ref\\.c$|eigenvalue_refinement_ref\\.c$|gbsvx_ref\\.c$|\
householder_givens_ref\\.c$|iterative_refinement_ref\\.c$|lansy_lanhd_ref\\.c$|\
missing_stubs\\.c$|extra_precise_stubs\\.c$|orgqr_ref\\.c$|ormqr_ref\\.c$|\
pocon_ref\\.c$|potrf_ref\\.c$|potri_ref\\.c$|qr_householder_ref\\.c$|\
stev_ref\\.c$|syev_ref\\.c$|sysv_ref\\.c$|sytri_ref\\.c$|\
tridiagonal_eigen_ref\\.c$|trtri_ref\\.c$|gbtrf_ref\\.c$")
list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX
    "[sdcz]potrf_ref\\.c$|[sdcz]potrs_ref\\.c$|[sdcz]potri_ref\\.c$|\
[sdcz]getrf_ref\\.c$|[sdcz]getri_ref\\.c$|[sdcz]getrs_ref\\.c$|\
[sdcz]geqrf_ref\\.c$|[sdcz]geqp3_ref\\.c$|[sdcz]gerqf_ref\\.c$|\
[sdcz]ungqr_ref\\.c$|[sd]orgqr_ref\\.c$|orgqr_ref\\.c$|\
[sdcz]unmqr_ref\\.c$|[sd]ormqr_ref\\.c$|ormqr_ref\\.c$|\
[cz]heev_ref\\.c$|[sd]syev_ref\\.c$")
list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX
    "missing_fortran_stubs\\.c$|[sdcz]lange_ref\\.c$|[sd]lansy_ref\\.c$|\
[cz]lanhe_ref\\.c$|[cz]symv_ref\\.c$")
# ScaLAPACK: remove only the alias file that duplicates scalapack_reference.c
list(FILTER SCALAPACK_SOURCES EXCLUDE REGEX "scalapack_no_underscore_aliases\\.c$")
# Unified GEMM: gemm_unified.c calls sgemm_/dgemm_/cgemm_/zgemm_ Fortran-style
list(FILTER UNIFIED_SOURCES EXCLUDE REGEX "gemm_unified\\.c")"""

print(f"Reading {cmake_path}...")
with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

print(f"File size: {len(content):,} bytes")

if old_block in content:
    print("Found old block. Replacing...")
    content = content.replace(old_block, new_block, 1)
    with open(cmake_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(content)
    print("SUCCESS: CMakeLists.txt updated.")
else:
    # Try with Windows line endings
    old_crlf = old_block.replace('\n', '\r\n')
    if old_crlf in content:
        print("Found old block (CRLF). Replacing...")
        content = content.replace(old_crlf, new_block, 1)
        with open(cmake_path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(content)
        print("SUCCESS: CMakeLists.txt updated.")
    else:
        print("ERROR: Old block not found. Dumping nearby lines for diagnosis:")
        lines = content.splitlines()
        for i, line in enumerate(lines):
            if 'zsymv_ref' in line or 'LAPACK_DRIVER_SOURCES' in line:
                start = max(0, i-2)
                end = min(len(lines), i+5)
                for j in range(start, end):
                    print(f"  {j+1}: {repr(lines[j])}")
                print()
        sys.exit(1)
