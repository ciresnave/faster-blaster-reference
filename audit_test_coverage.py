#!/usr/bin/env python3
"""
Compare LAPACK ops defined in spec vs tests actually present.
Extracts function names from the spec's LAPACK sections and checks for test files.
"""
import re, os, sys
from pathlib import Path

PROJECT = Path(__file__).parent
SPEC = Path(r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md")

# --------------------------------------------------------------------------
# 1. Extract ops from spec (backtick code names in the LAPACK sections)
# --------------------------------------------------------------------------
spec_text = SPEC.read_text(encoding='utf-8')

# Find the LAPACK section (lines after "## LAPACK:" up to "## COMBINED SUPERSET")
lapack_start = spec_text.find("## LAPACK: Linear Algebra Package")
lapack_end   = spec_text.find("## COMBINED SUPERSET")
lapack_section = spec_text[lapack_start:lapack_end]

# Also grab BLAS sections up to BLAS SUMMARY
blas_start = spec_text.find("## BLAS LEVEL 1")
blas_end   = spec_text.find("## BLAS SUMMARY")
blas_section = spec_text[blas_start:blas_end]

def extract_fn_names(text):
    """Extract function names like `ssytrf`, `cgetrf_`, `cblas_sgemm` from backtick code."""
    raw = re.findall(r'`([a-zA-Z][a-zA-Z0-9_]+)`', text)
    out = set()
    for name in raw:
        # Filter to plausible BLAS/LAPACK names
        if len(name) >= 4 and '_' not in name[:-1].rstrip('_'):
            out.add(name.rstrip('_').lower())
        elif re.match(r'^[a-z]{1,3}[a-z]{2,}', name, re.I):
            out.add(name.rstrip('_').lower())
    return out

# The spec lists ops like ` ssytrf ` or in table rows like `| ssytrf |`
# Better: extract patterns like s/d/c/z + identifier from table rows
def extract_from_tables(text):
    """Extract function names from '| `funcname` |' table patterns."""
    # Match: | `funcname` | or just bare function names in code blocks
    patterns = [
        r'\|\s*`([sdczSDCZ][a-zA-Z][a-zA-Z0-9_]+)`\s*\|',  # | `sgemm` |
        r'`([sdczSDCZ][a-zA-Z][a-zA-Z0-9_]+)`',              # `sgemm`
        r'^\s*\*?\*?([sdczSDCZ][a-zA-Z][a-zA-Z0-9_]+)\*?\*?\s*[-–]', # - sgemm -
    ]
    found = set()
    for pat in patterns:
        for m in re.finditer(pat, text, re.MULTILINE):
            name = m.group(1).lower().rstrip('_')
            if len(name) >= 4:
                found.add(name)
    return found

spec_blas_ops = extract_from_tables(blas_section)
spec_lapack_ops = extract_from_tables(lapack_section)

# --------------------------------------------------------------------------
# 2. Scan existing test files
# --------------------------------------------------------------------------  
def get_tested_ops(test_dir):
    """Return set of op names from test filenames (test_<op>_basic.c -> <op>)."""
    tested = set()
    d = PROJECT / 'tests' / test_dir
    if not d.exists():
        return tested
    for f in d.glob('test_*_basic.c'):
        op = f.stem.replace('test_', '').replace('_basic', '')
        tested.add(op.lower())
    return tested

blas_tested = (get_tested_ops('blas_l1') | get_tested_ops('blas_l2') | 
               get_tested_ops('blas_l3'))

lapack_tested = (get_tested_ops('lapack_drivers') | 
                 get_tested_ops('lapack_computational') | 
                 get_tested_ops('lapack_auxiliary') |
                 get_tested_ops('lapack_tier1'))

all_tested = blas_tested | lapack_tested

# --------------------------------------------------------------------------
# 3. Scan existing source files
# --------------------------------------------------------------------------
def get_source_ops(src_dir):
    """Return set of op names from source files."""
    ops = set()
    d = PROJECT / 'src' / src_dir
    if not d.exists():
        return ops
    for f in d.glob('*.c'):
        name = f.stem.lower()
        # strip suffixes: _ref, _cblas_wrapper, _fortran_wrapper, etc.
        for suffix in ['_ref', '_cblas', '_fortran', '_wrapper', '_cblas_wrappers', 
                       '_fortran_wrappers', '_blas_l1', '_blas_l2', '_blas_l3']:
            if name.endswith(suffix):
                # skip bulk wrapper files, process individual ones
                break
        else:
            ops.add(name)
    return ops

src_all = set()
for d in ['blas/level1','blas/level2','blas/level3',
          'lapack/auxiliary','lapack/computational','lapack/drivers',
          'lapack/decomposition','lapack/eigenvalue']:
    for f in (PROJECT / 'src' / d.replace('/',os.sep)).glob('*.c'):
        name = f.stem.lower()
        # strip suffixes
        for sfx in ['_ref','_cblas_wrappers','_fortran_wrappers','_cblas','_fortran','_wrappers']:
            if name.endswith(sfx):
                name = name[:-len(sfx)]
                break
        src_all.add(name)

# --------------------------------------------------------------------------
# 4. Better spec extraction: parse section by section
# --------------------------------------------------------------------------
# Parse subsections to get actual LAPACK op names
# The spec lists them as: `ssytrf` or in columns
# Let's extract ALL backtick names from each LAPACK subsection

def extract_lapack_ops_detailed(text):
    """
    Extract all plausible LAPACK/BLAS function names.
    Looks for patterns like `ssytrf`, `dgetrf`, etc.
    """
    found = {}
    # Categorize by subsection
    current_section = 'unknown'
    for line in text.splitlines():
        m = re.match(r'^#{2,4}\s+(.+)', line)
        if m:
            current_section = m.group(1)
        # Find backtick names
        names = re.findall(r'`([a-zA-Z][a-zA-Z0-9_]+)`', line)
        for n in names:
            nl = n.lower().rstrip('_')
            # Must look like a BLAS/LAPACK function: single letter prefix + 2+ chars
            if re.match(r'^[sdczSDCZ][a-zA-Z]{2,}', nl) and len(nl) >= 4:
                if nl not in found:
                    found[nl] = current_section
    return found

blas_ops_map   = extract_lapack_ops_detailed(blas_section)
lapack_ops_map = extract_lapack_ops_detailed(lapack_section)

all_spec_ops = {**blas_ops_map, **lapack_ops_map}

# --------------------------------------------------------------------------
# 5. Analyze gaps
# --------------------------------------------------------------------------
print("=" * 70)
print("COVERAGE ANALYSIS")
print("=" * 70)
print(f"\nSpec ops found (BLAS+LAPACK): {len(all_spec_ops)}")
print(f"Existing tests (all):          {len(all_tested)}")

missing_tests = {op: sec for op, sec in all_spec_ops.items() 
                 if op not in all_tested}

missing_source = {op: sec for op, sec in missing_tests.items()
                  if op not in src_all}

has_source_no_test = {op: sec for op, sec in missing_tests.items()
                      if op in src_all}

print(f"\nMissing tests total:           {len(missing_tests)}")
print(f"  - Has source, no test:       {len(has_source_no_test)}")
print(f"  - No source AND no test:     {len(missing_source)}")

# Categorize missing tests by section
from collections import Counter
missing_by_section = Counter()
for op, sec in missing_tests.items():
    # Shorten section name
    if 'DRIVER' in sec.upper() or 'Solvers' in sec or 'Eigenvalue' in sec or 'SVD' in sec:
        cat = 'lapack_drivers'
    elif 'COMPUTATIONAL' in sec.upper() or 'Factorization' in sec or 'Reduction' in sec or 'Hessenberg' in sec or 'Bidiagonal' in sec:
        cat = 'lapack_computational'
    elif 'AUXILIARY' in sec.upper() or 'Norm' in sec or 'Househ' in sec or 'Scaling' in sec:
        cat = 'lapack_auxiliary'
    elif 'BLAS' in sec.upper() or 'Level' in sec:
        cat = 'blas'
    else:
        cat = 'other: ' + sec[:50]
    missing_by_section[cat] += 1

print(f"\nMissing tests by category:")
for cat, count in sorted(missing_by_section.items()):
    print(f"  {cat}: {count}")

print(f"\n{'='*70}")
print("SAMPLE - first 50 ops with source but no test:")
print("="*70)
for i, (op, sec) in enumerate(sorted(has_source_no_test.items())):
    if i >= 50: break
    print(f"  {op:30s}  ({sec[:40]})")

print(f"\n{'='*70}")
print("SAMPLE - first 30 ops with no source AND no test:")
print("="*70)
for i, (op, sec) in enumerate(sorted(missing_source.items())):
    if i >= 30: break
    print(f"  {op:30s}  ({sec[:40]})")
