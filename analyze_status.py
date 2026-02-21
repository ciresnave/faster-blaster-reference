#!/usr/bin/env python3
"""
Analyze LAPACK Computational Routine Implementation Status
Compare BLAS_LAPACK_SUPERSET.md against actual src/lapack/computational implementations
"""

import os
import re
from pathlib import Path
from collections import defaultdict

# LAPACK Computational operations from BLAS_LAPACK_SUPERSET.md
# Organized by category
lapack_categories = {
    'Linear_Equations_General_Matrices': [
        'SGETRF', 'DGETRF', 'CGETRF', 'ZGETRF', 'SGETRS', 'DGETRS', 'CGETRS', 'ZGETRS',
        'SGECON', 'DGECON', 'CGECON', 'ZGECON', 'SGERFS', 'DGERFS', 'CGERFS', 'ZGERFS',
        'SGETRI', 'DGETRI', 'CGETRI', 'ZGETRI', 'SGEEQU', 'DGEEQU', 'CGEEQU', 'ZGEEQU'
    ],
    'Linear_Equations_Banded': [
        'SGBTRF', 'DGBTRF', 'CGBTRF', 'ZGBTRF', 'SGBTRS', 'DGBTRS', 'CGBTRS', 'ZGBTRS',
        'SGBCON', 'DGBCON', 'CGBCON', 'ZGBCON', 'SGBRFS', 'DGBRFS', 'CGBRFS', 'ZGBRFS',
        'SGBEQU', 'DGBEQU', 'CGBEQU', 'ZGBEQU'
    ],
    'Linear_Equations_Tridiagonal': [
        'SGTTRF', 'DGTTRF', 'CGTTRF', 'ZGTTRF', 'SGTTRS', 'DGTTRS', 'CGTTRS', 'ZGTTRS',
        'SGTCON', 'DGTCON', 'CGTCON', 'ZGTCON', 'SGTRFS', 'DGTRFS', 'CGTRFS', 'ZGTRFS'
    ],
    'Linear_Equations_Positive_Definite': [
        'SPOTRF', 'DPOTRF', 'CPOTRF', 'ZPOTRF', 'SPOTRS', 'DPOTRS', 'CPOTRS', 'ZPOTRS',
        'SPOTRI', 'DPOTRI', 'CPOTRI', 'ZPOTRI', 'SPOCON', 'DPOCON', 'CPOCON', 'ZPOCON',
        'SPORFS', 'DPORFS', 'CPORFS', 'ZPORFS', 'SPOEQU', 'DPOEQU', 'CPOEQU', 'ZPOEQU'
    ],
    'QR_Factorization': [
        'SGEQRF', 'DGEQRF', 'CGEQRF', 'ZGEQRF', 'SORGQR', 'DORGQR', 'CUNGQR', 'ZUNGQR',
        'SORMQR', 'DORMQR', 'CUNMQR', 'ZUNMQR', 'SGEQP3', 'DGEQP3', 'CGEQP3', 'ZGEQP3',
        'SGEQPF', 'DGEQPF', 'CGEQPF', 'ZGEQPF'
    ],
}

def scan_implementation_status():
    """Scan src/lapack/computational for implementation status"""
    lapack_dir = Path("src/lapack/computational")
    
    results = {
        'complete': [],
        'placeholder': [],
        'stub': [],
        'other': []
    }
    
    if not lapack_dir.exists():
        print(f"ERROR: {lapack_dir} does not exist")
        return results
    
    placeholder_markers = ['placeholder', 'todo', 'rough estimator', 'minimal implementation', 'copy rhs']
    stub_markers = ['-999', 'not yet implemented', 'operation marker', 'pending implementation']
    
    for c_file in sorted(lapack_dir.glob("*.c")):
        try:
            content = c_file.read_text(encoding='utf-8', errors='ignore')
            base_name = c_file.stem.upper()
            
            # Check for markers
            has_stub = any(marker in content for marker in stub_markers)
            has_placeholder = any(marker.lower() in content.lower() for marker in placeholder_markers)
            
            if has_stub:
                results['stub'].append(base_name)
            elif has_placeholder:
                results['placeholder'].append(base_name)
            else:
                results['complete'].append(base_name)
                
        except Exception as e:
            results['other'].append((c_file.name, str(e)))
    
    return results

def main():
    print("=" * 80)
    print("LAPACK COMPUTATIONAL ROUTINE IMPLEMENTATION STATUS ANALYSIS")
    print("=" * 80)
    print()
    
    # Get actual status
    status = scan_implementation_status()
    
    # Statistics
    total_files = len(status['complete']) + len(status['placeholder']) + len(status['stub'])
    complete_pct = (len(status['complete']) / total_files * 100) if total_files > 0 else 0
    placeholder_pct = (len(status['placeholder']) / total_files * 100) if total_files > 0 else 0
    stub_pct = (len(status['stub']) / total_files * 100) if total_files > 0 else 0
    
    print(f"TOTAL FILES IN src/lapack/computational: {total_files}")
    print(f"  ✅ Complete:      {len(status['complete']):3d} ({complete_pct:5.1f}%)")
    print(f"  ⏳ Placeholder:   {len(status['placeholder']):3d} ({placeholder_pct:5.1f}%)")
    print(f"  ❌ Stub:         {len(status['stub']):3d} ({stub_pct:5.1f}%)")
    print()
    
    # Check superset coverage
    all_superset_ops = []
    for cat, ops in lapack_categories.items():
        all_superset_ops.extend(ops)
    
    all_files = set(status['complete'] + status['placeholder'] + status['stub'])
    superset_set = set(op.lower() for op in all_superset_ops)
    files_set = set(f.lower() for f in all_files)
    
    missing_in_superset = files_set - superset_set
    missing_in_files = superset_set - files_set
    
    print(f"SUPERSET OPERATIONS (sampled): {len(all_superset_ops)} operations")
    print(f"Files in directory: {len(all_files)}")
    print()
    
    if missing_in_files:
        print(f"Missing from implementation ({len(missing_in_files)}):")
        for op in sorted(missing_in_files)[:20]:
            print(f"  - {op}")
        if len(missing_in_files) > 20:
            print(f"  ... and {len(missing_in_files) - 20} more")
        print()
    
    # List placeholder routines by category
    print("=" * 80)
    print("PLACEHOLDER ROUTINES BY CATEGORY")
    print("=" * 80)
    print()
    
    placeholder_by_cat = defaultdict(list)
    for ph in status['placeholder']:
        # Try to categorize
        ph_lower = ph.lower()
        if 'gttr' in ph_lower or 'gttrf' in ph_lower or 'gttrs' in ph_lower or 'gtcon' in ph_lower or 'gtrfs' in ph_lower:
            cat = 'Tridiagonal General'
        elif 'pttr' in ph_lower or 'pttrf' in ph_lower or 'pttrs' in ph_lower or 'ptcon' in ph_lower or 'ptrfs' in ph_lower:
            cat = 'Tridiagonal Positive Definite'
        elif 'sbtr' in ph_lower or 'sbtrf' in ph_lower:
            cat = 'Symmetric Banded'
        elif 'hbtr' in ph_lower or 'hbtrf' in ph_lower:
            cat = 'Hermitian Banded'
        elif 'sptrf' in ph_lower or 'sptri' in ph_lower or 'sptrs' in ph_lower or 'spcon' in ph_lower or 'sprfs' in ph_lower:
            cat = 'Symmetric Packed'
        elif 'hptrf' in ph_lower or 'hptri' in ph_lower or 'hptrs' in ph_lower or 'hpcon' in ph_lower or 'hprfs' in ph_lower:
            cat = 'Hermitian Packed'
        elif 'sytrf' in ph_lower or 'sytri' in ph_lower or 'sytrs' in ph_lower or 'sycon' in ph_lower or 'syrfs' in ph_lower:
            cat = 'Symmetric Indefinite'
        elif 'hetrf' in ph_lower or 'hetri' in ph_lower or 'hetrs' in ph_lower or 'hecon' in ph_lower or 'herfs' in ph_lower:
            cat = 'Hermitian Indefinite'
        elif 'tbtrs' in ph_lower or 'tbcon' in ph_lower or 'tbrfs' in ph_lower:
            cat = 'Triangular Banded'
        elif 'tptrs' in ph_lower or 'tpcon' in ph_lower or 'tprfs' in ph_lower:
            cat = 'Triangular Packed'
        elif 'trfs' in ph_lower or 'trevc' in ph_lower or 'tgevc' in ph_lower:
            cat = 'Triangular/Eigenvalue'
        elif 'geqrf' in ph_lower or 'gequp' in ph_lower or 'orq' in ph_lower or 'ungq' in ph_lower or 'orm' in ph_lower or 'unm' in ph_lower:
            cat = 'QR/Orthogonal'
        elif 'steg' in ph_lower or 'stein' in ph_lower or 'step' in ph_lower:
            cat = 'Eigenvalue Tridiagonal'
        elif 'gege' in ph_lower or 'tges' in ph_lower or 'tgsy' in ph_lower or 'tgex' in ph_lower or 'tgsj' in ph_lower or 'tgsn' in ph_lower:
            cat = 'Generalized Eigenvalue'
        else:
            cat = 'Other'
        
        placeholder_by_cat[cat].append(ph)
    
    for cat in sorted(placeholder_by_cat.keys()):
        ops = sorted(placeholder_by_cat[cat])
        print(f"{cat} ({len(ops)}):")
        for op in ops:
            print(f"  - {op.lower()}.c")
        print()
    
    print("=" * 80)
    print("SUMMARY")
    print("=" * 80)
    print(f"Operations with placeholders that need implementation: {len(status['placeholder'])}")
    print(f"Operations already fully implemented: {len(status['complete'])}")
    print()

if __name__ == '__main__':
    main()

