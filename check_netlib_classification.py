#!/usr/bin/env python3
"""
Check if Netlib LAPACK's classification of driver vs computational operations
matches the blas-lapack-reference directory structure.
"""

from pathlib import Path
import os

IMPL_BASE = Path("c:/Users/cires/OneDrive/Documents/projects/blas-lapack-reference/src/lapack")

# Based on Netlib documentation:
# https://www.netlib.org/lapack/lug/node26.html - Driver routines for Linear Equations
# https://www.netlib.org/lapack/lug/node27.html - Driver routines for LLS
# https://www.netlib.org/lapack/lug/node38.html - Computational routines for Linear Equations

# Sample of operations explicitly listed by Netlib as DRIVER routines
netlib_drivers = [
    # Linear equation solvers (simple drivers ending in -SV)
    'sgesv', 'dgesv', 'cgesv', 'zgesv',  # General
    'sgbsv', 'dgbsv', 'cgbsv', 'zgbsv',  # General band
    'sgtsv', 'dgtsv', 'cgtsv', 'zgtsv',  # General tridiagonal
    'sposv', 'dposv', 'cposv', 'zposv',  # Symmetric/Hermitian positive definite
    'sppsv', 'dppsv', 'cppsv', 'zppsv',  # Symmetric/Hermitian positive definite packed
    'spbsv', 'dpbsv', 'cpbsv', 'zpbsv',  # Symmetric/Hermitian positive definite band
    'sptsv', 'dptsv', 'cptsv', 'zptsv',  # Symmetric/Hermitian positive definite tridiagonal
    'ssysv', 'dsysv', 'chesv', 'zhesv',  # Symmetric/Hermitian indefinite
    'csysv', 'zsysv',                     # Complex symmetric
    'sspsv', 'dspsv', 'chpsv', 'zhpsv',  # Symmetric/Hermitian indefinite packed
    'cspsv', 'zspsv',                     # Complex symmetric packed
    
    # Linear equation solvers (expert drivers ending in -SVX)
    'sgesvx', 'dgesvx', 'cgesvx', 'zgesvx',
    'sgbsvx', 'dgbsvx', 'cgbsvx', 'zgbsvx',
    'sgtsvx', 'dgtsvx', 'cgtsvx', 'zgtsvx',
    'sposvx', 'dposvx', 'cposvx', 'zposvx',
    'sppsvx', 'dppsvx', 'cppsvx', 'zppsvx',
    'spbsvx', 'dpbsvx', 'cpbsvx', 'zpbsvx',
    'sptsvx', 'dptsvx', 'cptsvx', 'zptsvx',
    'ssysvx', 'dsysvx', 'chesvx', 'zhesvx',
    'csysvx', 'zsysvx',
    'sspsvx', 'dspsvx', 'chpsvx', 'zhpsvx',
    'cspsvx', 'zspsvx',
    
    # Least squares problems (DRIVER routines according to node27.html)
    'sgels', 'dgels', 'cgels', 'zgels',      # LLS using QR/LQ
    'sgelsy', 'dgelsy', 'cgelsy', 'zgelsy',  # LLS using complete orthogonal
    'sgelss', 'dgelss', 'cgelss', 'zgelss',  # LLS using SVD
    'sgelsd', 'dgelsd', 'cgelsd', 'zgelsd',  # LLS using divide-and-conquer SVD
]

# Sample of operations explicitly listed by Netlib as COMPUTATIONAL routines
netlib_computational = [
    # Linear equations computational (from node38.html Table 2.7)
    'sgetrf', 'dgetrf', 'cgetrf', 'zgetrf',  # LU factorization
    'sgetrs', 'dgetrs', 'cgetrs', 'zgetrs',  # Solve using LU
    'sgecon', 'dgecon', 'cgecon', 'zgecon',  # Condition number
    'sgerfs', 'dgerfs', 'cgerfs', 'zgerfs',  # Error bounds
    'sgetri', 'dgetri', 'cgetri', 'zgetri',  # Invert
    'sgeequ', 'dgeequ', 'cgeequ', 'zgeequ',  # Equilibrate
    
    'sgbtrf', 'dgbtrf', 'cgbtrf', 'zgbtrf',  # Band LU factorization
    'sgbtrs', 'dgbtrs', 'cgbtrs', 'zgbtrs',
    'sgbcon', 'dgbcon', 'cgbcon', 'zgbcon',
    'sgbrfs', 'dgbrfs', 'cgbrfs', 'zgbrfs',
    'sgbequ', 'dgbequ', 'cgbequ', 'zgbequ',
    
    'sgttrf', 'dgttrf', 'cgttrf', 'zgttrf',  # Tridiagonal LU
    'sgttrs', 'dgttrs', 'cgttrs', 'zgttrs',
    'sgtcon', 'dgtcon', 'cgtcon', 'zgtcon',
    'sgtrfs', 'dgtrfs', 'cgtrfs', 'zgtrfs',
    
    'spotrf', 'dpotrf', 'cpotrf', 'zpotrf',  # Cholesky factorization
    'spotrs', 'dpotrs', 'cpotrs', 'zpotrs',
    'spocon', 'dpocon', 'cpocon', 'zpocon',
    'sporfs', 'dporfs', 'cporfs', 'zporfs',
    'spotri', 'dpotri', 'cpotri', 'zpotri',
    'spoequ', 'dpoequ', 'cpoequ', 'zpoequ',
]

def check_location(op_name, expected_dir):
    """Check if operation is in the expected directory."""
    drivers_path = IMPL_BASE / 'drivers' / f'{op_name}.c'
    computational_path = IMPL_BASE / 'computational' / f'{op_name}.c'
    
    in_drivers = drivers_path.exists()
    in_computational = computational_path.exists()
    
    if expected_dir == 'drivers':
        if in_drivers:
            return 'CORRECT', 'drivers'
        elif in_computational:
            return 'MISPLACED', 'computational'
        else:
            return 'MISSING', None
    else:  # expected_dir == 'computational'
        if in_computational:
            return 'CORRECT', 'computational'
        elif in_drivers:
            return 'MISPLACED', 'drivers'
        else:
            return 'MISSING', None

def main():
    print("=" * 80)
    print("NETLIB CLASSIFICATION vs. BLAS-LAPACK-REFERENCE DIRECTORY STRUCTURE")
    print("=" * 80)
    print()
    
    print("Checking operations that Netlib explicitly classifies as DRIVER routines:")
    print("-" * 80)
    
    driver_correct = 0
    driver_misplaced = 0
    driver_missing = 0
    misplaced_drivers = []
    missing_drivers = []
    
    for op in netlib_drivers:
        status, location = check_location(op, 'drivers')
        if status == 'CORRECT':
            driver_correct += 1
        elif status == 'MISPLACED':
            driver_misplaced += 1
            misplaced_drivers.append((op, location))
        else:
            driver_missing += 1
            missing_drivers.append(op)
    
    print(f"✅ Correctly placed in drivers/: {driver_correct}/{len(netlib_drivers)}")
    print(f"⚠️  Found in computational/ instead: {driver_misplaced}/{len(netlib_drivers)}")
    print(f"❌ Missing entirely: {driver_missing}/{len(netlib_drivers)}")
    
    if misplaced_drivers:
        print(f"\nOperations Netlib calls 'drivers' but found in computational/:")
        for op, loc in misplaced_drivers[:15]:
            print(f"  - {op}")
        if len(misplaced_drivers) > 15:
            print(f"  ... and {len(misplaced_drivers) - 15} more")
    
    if missing_drivers:
        print(f"\nOperations Netlib calls 'drivers' but not found:")
        for op in missing_drivers[:10]:
            print(f"  - {op}")
        if len(missing_drivers) > 10:
            print(f"  ... and {len(missing_drivers) - 10} more")
    
    print()
    print("Checking operations that Netlib explicitly classifies as COMPUTATIONAL routines:")
    print("-" * 80)
    
    comp_correct = 0
    comp_misplaced = 0
    comp_missing = 0
    misplaced_comp = []
    missing_comp = []
    
    for op in netlib_computational:
        status, location = check_location(op, 'computational')
        if status == 'CORRECT':
            comp_correct += 1
        elif status == 'MISPLACED':
            comp_misplaced += 1
            misplaced_comp.append((op, location))
        else:
            comp_missing += 1
            missing_comp.append(op)
    
    print(f"✅ Correctly placed in computational/: {comp_correct}/{len(netlib_computational)}")
    print(f"⚠️  Found in drivers/ instead: {comp_misplaced}/{len(netlib_computational)}")
    print(f"❌ Missing entirely: {comp_missing}/{len(netlib_computational)}")
    
    if misplaced_comp:
        print(f"\nOperations Netlib calls 'computational' but found in drivers/:")
        for op, loc in misplaced_comp[:15]:
            print(f"  - {op}")
        if len(misplaced_comp) > 15:
            print(f"  ... and {len(misplaced_comp) - 15} more")
    
    if missing_comp:
        print(f"\nOperations Netlib calls 'computational' but not found:")
        for op in missing_comp[:10]:
            print(f"  - {op}")
        if len(missing_comp) > 10:
            print(f"  ... and {len(missing_comp) - 10} more")
    
    print()
    print("=" * 80)
    print("SUMMARY")
    print("=" * 80)
    
    total_checked = len(netlib_drivers) + len(netlib_computational)
    total_correct = driver_correct + comp_correct
    total_misplaced = driver_misplaced + comp_misplaced
    
    print(f"\nTotal operations checked: {total_checked}")
    print(f"Correctly placed according to Netlib: {total_correct} ({total_correct/total_checked*100:.1f}%)")
    print(f"Misplaced according to Netlib: {total_misplaced} ({total_misplaced/total_checked*100:.1f}%)")
    
    if total_misplaced > 0:
        print(f"\n⚠️  blas-lapack-reference's directory organization DIFFERS from Netlib's")
        print(f"    functional classification by {total_misplaced} operations ({total_misplaced/total_checked*100:.1f}%).")
        print(f"\n    Specifically:")
        print(f"    - {driver_misplaced} operations Netlib calls 'drivers' are in computational/")
        print(f"    - {comp_misplaced} operations Netlib calls 'computational' are in drivers/")
    else:
        print(f"\n✅ blas-lapack-reference's directory organization MATCHES Netlib's classification!")

if __name__ == '__main__':
    main()

