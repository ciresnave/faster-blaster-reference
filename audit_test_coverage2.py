#!/usr/bin/env python3
"""
Thorough spec-vs-tests audit.
Reads all LAPACK+BLAS sections, extracts ALL numbered ops, compares to tests.
"""
import re, sys
from pathlib import Path
from collections import defaultdict, Counter

PROJECT = Path(__file__).parent
SPEC = Path(r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md")

spec_text = SPEC.read_text(encoding='utf-8')

# -----------------------------------------------------------------------
# 1. Extract SPEC ops: parse numbered lists "N. `NAME` - description"
# -----------------------------------------------------------------------
# Pattern: start of line, optional number+dot, optional space, backtick-NAME
# e.g.: "1. `SGETRF` - LU factorization"
# Also bare lowercase like: "- `sgemm` (alias)"

def extract_all_spec_ops(text, start_marker, end_marker):
    start = text.find(start_marker)
    end   = text.find(end_marker)
    if start == -1: return {}
    section_text = text[start:end] if end != -1 else text[start:]
    
    ops = {}  # name -> section
    cur_section = "root"
    
    for line in section_text.splitlines():
        # Track current subsection
        m = re.match(r'^#{1,5}\s+(.+)', line)
        if m:
            cur_section = m.group(1).strip()
            continue
        
        # Match numbered items with backtick names: "N. `FUNCNAME`"
        # Also match: "- `FUNCNAME`" or just "`FUNCNAME`" at start
        m = re.search(r'`([A-Za-z][A-Za-z0-9_]+)`', line)
        if m:
            name = m.group(1).lower().rstrip('_')
            # Must be at least 4 chars and look like a function name
            # Allow: sgetrf, dgemm, ilaenv, lsame, xerbla, cla_gbamv, etc.
            if len(name) >= 3 and re.match(r'^[a-zA-Z][a-zA-Z0-9_]+$', name):
                # Skip non-function things (single chars, common words, etc)
                skip_words = {'blas','lapack','api','gpu','cpu','mkl','roc',
                              'amd','mpi','row','col','nrhs','lda','incx','incy',
                              'transa','transb','uplo','diag','side','trans',
                              'alpha','beta','info','work','lwork','iwork',
                              'rwork','lrwork','liwork','anorm','rcond',
                              'float','double','int','char','void','true','false',
                              'null','none','auto','real','imag','conj',
                              'cblas','clapack','lapacke','status','error',
                              'single','complex'}
                if name not in skip_words and not name.isdigit():
                    # Filter to look like BLAS/LAPACK: starts with prefix letter + body
                    # Allow: s*, d*, c*, z*, i*, l*, x*, p*, h*, e*, etc.
                    if name not in ops:
                        ops[name] = cur_section
    return ops

# Extract from BLAS and LAPACK sections
blas_ops  = extract_all_spec_ops(spec_text, "## BLAS LEVEL 1", "## BLAS SUMMARY")
lapack_ops = extract_all_spec_ops(spec_text, "## LAPACK: Linear Algebra Package", "## COMBINED SUPERSET")

print(f"Extracted ops from spec (BLAS): {len(blas_ops)}")
print(f"Extracted ops from spec (LAPACK): {len(lapack_ops)}")

# -----------------------------------------------------------------------
# 2. Categorize LAPACK section by subsection header (driver/comp/aux)
# -----------------------------------------------------------------------
def extract_with_category(text, start_marker, end_marker):
    start = text.find(start_marker)
    end   = text.find(end_marker)
    if start == -1: return {}
    section_text = text[start:end] if end != -1 else text[start:]
    
    ops = {}  # name -> (section_text, category)
    cur_section = "root"
    cur_category = "unknown"
    
    for line in section_text.splitlines():
        m = re.match(r'^#{1,5}\s+(.+)', line)
        if m:
            cur_section = m.group(1).strip()
            if 'DRIVER' in cur_section.upper():
                cur_category = 'driver'
            elif 'COMPUTATIONAL' in cur_section.upper():
                cur_category = 'computational'
            elif 'AUXILIARY' in cur_section.upper():
                cur_category = 'auxiliary'
            continue
        
        m = re.search(r'`([A-Za-z][A-Za-z0-9_]+)`', line)
        if m:
            name = m.group(1).lower().rstrip('_')
            skip_words = {'blas','lapack','api','gpu','cpu','mkl','roc','amd',
                          'mpi','float','double','int','char','void','true',
                          'false','null','none','auto','real','imag','conj',
                          'cblas','clapack','lapacke','single','complex',
                          'transa','transb','uplo','diag','side','trans',
                          'alpha','beta','info','work','lwork','iwork','rwork',
                          'anorm','rcond','nrhs','lda','incx','incy'}
            if len(name) >= 3 and name not in skip_words:
                if name not in ops:
                    ops[name] = (cur_section, cur_category)
    return ops

lapack_cat_ops = extract_with_category(spec_text, 
    "## LAPACK: Linear Algebra Package", "## COMBINED SUPERSET")

driver_ops = {k for k,(s,c) in lapack_cat_ops.items() if c=='driver'}
comp_ops   = {k for k,(s,c) in lapack_cat_ops.items() if c=='computational'}
aux_ops    = {k for k,(s,c) in lapack_cat_ops.items() if c=='auxiliary'}

print(f"\nLAPACK by category (spec named ops):")
print(f"  drivers:       {len(driver_ops):4d}  (spec claims 246)")
print(f"  computational: {len(comp_ops):4d}  (spec claims 840)")
print(f"  auxiliary:     {len(aux_ops):4d}  (spec claims 380)")

# -----------------------------------------------------------------------
# 3. Test file inventory
# -----------------------------------------------------------------------
def get_tested(test_dir):
    d = PROJECT / 'tests' / test_dir
    if not d.exists(): return set()
    return {f.stem.replace('test_','').replace('_basic','').lower()
            for f in d.glob('test_*_basic.c')}

driver_tested = get_tested('lapack_drivers')
comp_tested   = get_tested('lapack_computational')
aux_tested    = get_tested('lapack_auxiliary')
tier1_tested  = get_tested('lapack_tier1')
all_lapack_tested = driver_tested | comp_tested | aux_tested | tier1_tested
blas_tested = (get_tested('blas_l1') | get_tested('blas_l2') | get_tested('blas_l3'))

print(f"\nExisting tests:")
print(f"  BLAS:                  {len(blas_tested):4d}")
print(f"  LAPACK drivers:        {len(driver_tested):4d}")
print(f"  LAPACK computational:  {len(comp_tested):4d}")
print(f"  LAPACK auxiliary:      {len(aux_tested):4d}")
print(f"  LAPACK tier1:          {len(tier1_tested):4d}")

# -----------------------------------------------------------------------
# 4. Gap analysis
# -----------------------------------------------------------------------
all_spec = set(blas_ops) | set(lapack_ops)
all_tested = blas_tested | all_lapack_tested

# Source inventory
src_all = set()
for subdir in ['blas/level1','blas/level2','blas/level3',
               'lapack/auxiliary','lapack/computational','lapack/drivers',
               'lapack/decomposition','lapack/eigenvalue']:
    d = PROJECT / 'src' / subdir.replace('/', '\\')
    if not d.exists(): continue
    for f in d.glob('*.c'):
        name = f.stem.lower()
        for sfx in ['_ref','_cblas_wrappers','_fortran_wrappers','_cblas','_fortran','_wrappers']:
            if name.endswith(sfx):
                name = name[:-len(sfx)]
                break
        src_all.add(name)

# Gaps by LAPACK section
def gap_report(spec_set, tested_set, src_set, label):
    missing = spec_set - tested_set
    missing_src = missing - src_set
    has_src = missing & src_set
    print(f"\n{'='*60}")
    print(f"  {label}")
    print(f"  Spec ops: {len(spec_set)}, Tests: {len(tested_set)}, Gap: {len(missing)}")
    print(f"  Missing: {len(missing)} total = {len(has_src)} (has source, no test) + {len(missing_src)} (no source)")
    if missing:
        print(f"  Missing ops (first 40):")
        for op in sorted(missing)[:40]:
            status = "SRC_OK" if op in src_set else "NO_SRC"
            print(f"    [{status}] {op}")
    return missing

driver_missing = gap_report(driver_ops, driver_tested, src_all, 
                             "LAPACK DRIVERS (spec: 246)")
comp_missing   = gap_report(comp_ops, comp_tested, src_all,
                             "LAPACK COMPUTATIONAL (spec: 840)")
aux_missing    = gap_report(aux_ops, aux_tested, src_all,
                             "LAPACK AUXILIARY (spec: 380)")
blas_missing   = gap_report(set(blas_ops), blas_tested, src_all,
                             "BLAS (spec: 174)")

total_missing = driver_missing | comp_missing | aux_missing | blas_missing
print(f"\n{'='*60}")
print(f"TOTAL MISSING TESTS: {len(total_missing)}")
print(f"  Has source: {len(total_missing & src_all)}")
print(f"  No source:  {len(total_missing - src_all)}")
