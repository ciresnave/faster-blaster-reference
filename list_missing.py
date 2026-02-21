#!/usr/bin/env python3
"""Generate stub files for all missing operations"""

import os
import csv

# Read current inventory
with open('operation_inventory.csv', 'r') as f:
    reader = csv.DictReader(f)
    current_ops = {row['Filename'].replace('.c', '').lower(): row['Category'] 
                   for row in reader}

# Define all expected operations from BLAS_LAPACK_SUPERSET.md

# ============================================================================
# BLAS L1 (56 total)
# ============================================================================
blas_l1 = [
    # Rotation (14)
    'srotg', 'drotg', 'crotg', 'zrotg', 'srotmg', 'drotmg',
    'srot', 'drot', 'crot', 'zrot', 'csrot', 'zdrot', 'srotm', 'drotm',
    # Vector (32)
    'sswap', 'dswap', 'cswap', 'zswap',
    'sscal', 'dscal', 'cscal', 'zscal', 'csscal', 'zdscal',
    'scopy', 'dcopy', 'ccopy', 'zcopy',
    'saxpy', 'daxpy', 'caxpy', 'zaxpy',
    'sdot', 'ddot', 'cdotu', 'zdotu', 'cdotc', 'zdotc',
    'snrm2', 'dnrm2', 'scnrm2', 'dznrm2',
    'sasum', 'dasum', 'scasum', 'dzasum',
    # Indexing (4)
    'isamax', 'idamax', 'icamax', 'izamax',
    # Extended precision (2)
    'sdsdot', 'dsdot'
]

# ============================================================================
# BLAS L2 (74 total)
# ============================================================================
blas_l2 = [
    # General (14)
    'sgemv', 'dgemv', 'cgemv', 'zgemv',
    'sgbmv', 'dgbmv', 'cgbmv', 'zgbmv',
    'sger', 'dger', 'cgeru', 'zgeru', 'cgerc', 'zgerc',
    # Symmetric (28)
    'ssymv', 'dsymv', 'csymv', 'zsymv',
    'ssyr', 'dsyr', 'csyr', 'zsyr',
    'ssyr2', 'dsyr2', 'csyr2', 'zsyr2',
    'ssbmv', 'dsbmv', 'csbmv', 'zsbmv',
    'sspmv', 'dspmv', 'cspmv', 'zspmv',
    'sspr', 'dspr', 'cspr', 'zspr',
    'sspr2', 'dspr2', 'cspr2', 'zspr2',
    # Hermitian (14)
    'chemv', 'zhemv', 'cher', 'zher', 'cher2', 'zher2',
    'chbmv', 'zhbmv', 'chpmv', 'zhpmv', 'chpr', 'zhpr', 'chpr2', 'zhpr2',
    # Triangular (24)
    'strmv', 'dtrmv', 'ctrmv', 'ztrmv',
    'strsv', 'dtrsv', 'ctrsv', 'ztrsv',
    'stbmv', 'dtbmv', 'ctbmv', 'ztbmv',
    'stbsv', 'dtbsv', 'ctbsv', 'ztbsv',
    'stpmv', 'dtpmv', 'ctpmv', 'ztpmv',
    'stpsv', 'dtpsv', 'ctpsv', 'ztpsv',
]

# ============================================================================
# LAPACK DRIVERS (232 total) - abbreviated list, full enumeration would be long
# ============================================================================
lapack_drivers = []

# Linear System Solvers (68)
for prefix in ['s', 'd', 'c', 'z']:
    lapack_drivers.extend([
        f'{prefix}gesv', f'{prefix}gesvx',  # General (8)
        f'{prefix}gbsv', f'{prefix}gbsvx',  # Banded (8)
        f'{prefix}gtsv', f'{prefix}gtsvx',  # Tridiagonal (8)
        f'{prefix}posv', f'{prefix}posvx',  # Positive definite (8)
        f'{prefix}ppsv', f'{prefix}ppsvx',  # Packed PD (8)
        f'{prefix}pbsv', f'{prefix}pbsvx',  # Banded PD (8)
        f'{prefix}ptsv', f'{prefix}ptsvx',  # Tridiagonal PD (8)
    ])
    if prefix in ['s', 'd']:
        lapack_drivers.extend([f'{prefix}sysv', f'{prefix}sysvx'])  # Symmetric (8)
        lapack_drivers.extend([f'{prefix}spsv', f'{prefix}spsvx'])  # Packed symmetric (4)
    else:
        lapack_drivers.extend([f'{prefix}sysv', f'{prefix}sysvx'])  # Complex symmetric (8)
        if prefix == 'c':
            lapack_drivers.extend(['chesv', 'chesvx', 'chpsv'])  # Hermitian (3)
        else:
            lapack_drivers.extend(['zhesv', 'zhesvx', 'zhpsv'])  # Hermitian (3)

# Add more driver families
for prefix in ['s', 'd', 'c', 'z']:
    lapack_drivers.extend([
        # Least squares (16)
        f'{prefix}gels', f'{prefix}gelsy', f'{prefix}gelss', f'{prefix}gelsd',
        # Generalized LS (8)
        f'{prefix}gglse', f'{prefix}ggglm',
        # Eigenvalue (52 operations - many variants)
        f'{prefix}syev', f'{prefix}syevx', f'{prefix}syevd', f'{prefix}syevr' if prefix in ['s','d'] else '',
        f'{prefix}heev', f'{prefix}heevx', f'{prefix}heevd', f'{prefix}heevr' if prefix in ['c','z'] else '',
        f'{prefix}spev', f'{prefix}spevx', f'{prefix}spevd' if prefix in ['s','d'] else '',
        f'{prefix}hpev', f'{prefix}hpevx', f'{prefix}hpevd' if prefix in ['c','z'] else '',
        f'{prefix}sbev', f'{prefix}sbevx', f'{prefix}sbevd' if prefix in ['s','d'] else '',
        f'{prefix}hbev', f'{prefix}hbevx', f'{prefix}hbevd' if prefix in ['c','z'] else '',
        # Non-symmetric eigenvalue (16)
        f'{prefix}gees', f'{prefix}geesx', f'{prefix}geev', f'{prefix}geevx',
        # SVD (8)
        f'{prefix}gesvd', f'{prefix}gesdd',
        # Generalized eigenvalue (48)
        f'{prefix}sygv', f'{prefix}sygvx', f'{prefix}sygvd' if prefix in ['s','d'] else '',
        f'{prefix}hegv', f'{prefix}hegvx', f'{prefix}hegvd' if prefix in ['c','z'] else '',
        f'{prefix}spgv', f'{prefix}spgvx', f'{prefix}spgvd' if prefix in ['s','d'] else '',
        f'{prefix}hpgv', f'{prefix}hpgvx', f'{prefix}hpgvd' if prefix in ['c','z'] else '',
        f'{prefix}sbgv', f'{prefix}sbgvx', f'{prefix}sbgvd' if prefix in ['s','d'] else '',
        f'{prefix}hbgv', f'{prefix}hbgvx', f'{prefix}hbgvd' if prefix in ['c','z'] else '',
        # Generalized non-symmetric (16)
        f'{prefix}gges', f'{prefix}ggesx', f'{prefix}ggev', f'{prefix}ggevx',
        # Generalized SVD (4)
        f'{prefix}ggsvd',
    ])

# Special cases for real-only eigenvalue
for prefix in ['s', 'd']:
    lapack_drivers.extend([
        f'{prefix}stev', f'{prefix}stevx', f'{prefix}stevd', f'{prefix}stevr',
        f'{prefix}steqr',
    ])
for prefix in ['c', 'z']:
    lapack_drivers.append(f'{prefix}steqr')

# Clean up empty strings
lapack_drivers = [op for op in lapack_drivers if op]

# Find missing operations
missing = {}
missing['BLAS L1'] = [op for op in blas_l1 if op not in current_ops]
missing['BLAS L2'] = [op for op in blas_l2 if op not in current_ops]
missing['LAPACK Driver'] = [op for op in lapack_drivers if op not in current_ops]

print("=" * 80)
print("MISSING OPERATIONS SUMMARY")
print("=" * 80)
for category, ops in missing.items():
    print(f"\n{category}: {len(ops)} missing")
    if len(ops) <= 20:
        print(f"  {', '.join(sorted(ops))}")
    else:
        print(f"  First 20: {', '.join(sorted(ops)[:20])}")
        print(f"  ... and {len(ops)-20} more")

total_missing = sum(len(ops) for ops in missing.values())
print(f"\n{'='*80}")
print(f"TOTAL MISSING: {total_missing} operations")
print(f"{'='*80}")

