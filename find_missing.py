#!/usr/bin/env python3
"""Find missing operations compared to BLAS_LAPACK_SUPERSET.md"""

import csv

# Expected from BLAS_LAPACK_SUPERSET.md
expected_blas_l1 = [
    # Rotation operations (14)
    'srotg', 'drotg', 'crotg', 'zrotg',
    'srotmg', 'drotmg',
    'srot', 'drot', 'crot', 'zrot',
    'csrot', 'zdrot',
    'srotm', 'drotm',
    # Vector operations (32)
    'sswap', 'dswap', 'cswap', 'zswap',
    'sscal', 'dscal', 'cscal', 'zscal',
    'csscal', 'zdscal',
    'scopy', 'dcopy', 'ccopy', 'zcopy',
    'saxpy', 'daxpy', 'caxpy', 'zaxpy',
    'sdot', 'ddot', 'cdotu', 'zdotu', 'cdotc', 'zdotc',
    'snrm2', 'dnrm2', 'scnrm2', 'dznrm2',
    'sasum', 'dasum', 'scasum', 'dzasum',
    # Indexing (4)
    'isamax', 'idamax', 'icamax', 'izamax',
    # Extended precision (2 additional)
    'sdsdot', 'dsdot'
]

expected_blas_l2 = [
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
    'chemv', 'zhemv',
    'cher', 'zher',
    'cher2', 'zher2',
    'chbmv', 'zhbmv',
    'chpmv', 'zhpmv',
    'chpr', 'zhpr',
    'chpr2', 'zhpr2',
    # Triangular (24)
    'strmv', 'dtrmv', 'ctrmv', 'ztrmv',
    'strsv', 'dtrsv', 'ctrsv', 'ztrsv',
    'stbmv', 'dtbmv', 'ctbmv', 'ztbmv',
    'stbsv', 'dtbsv', 'ctbsv', 'ztbsv',
    'stpmv', 'dtpmv', 'ctpmv', 'ztpmv',
    'stpsv', 'dtpsv', 'ctpsv', 'ztpsv',
]

# Read current inventory
with open('operation_inventory.csv', 'r') as f:
    reader = csv.DictReader(f)
    current = [(row['Category'], row['Filename'].replace('.c', '').lower()) for row in reader]

current_l1 = [op for cat, op in current if cat == 'BLAS L1']
current_l2 = [op for cat, op in current if cat == 'BLAS L2']

missing_l1 = sorted(set(expected_blas_l1) - set(current_l1))
missing_l2 = sorted(set(expected_blas_l2) - set(current_l2))

print(f"Expected BLAS L1: {len(expected_blas_l1)}")
print(f"Current BLAS L1: {len(current_l1)}")
print(f"Missing BLAS L1: {len(missing_l1)}")
print(f"  {', '.join(missing_l1)}\n")

print(f"Expected BLAS L2: {len(expected_blas_l2)}")
print(f"Current BLAS L2: {len(current_l2)}")
print(f"Missing BLAS L2: {len(missing_l2)}")
print(f"  {', '.join(missing_l2)}\n")

print(f"Total missing BLAS: {len(missing_l1) + len(missing_l2)}")

