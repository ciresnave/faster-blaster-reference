#!/usr/bin/env python3
"""
Find operations from FASTER-BLASTER-OPERATIONS-SUPERSET.md that lack tests.
Outputs missing operation names by category.
"""
import os, re

ROOT = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
SUPERSET = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md"

# ── 1. Collect all operations from the superset doc ──────────────────────────
# Operations appear as backtick-wrapped uppercase names like `SAXPY`, `DGEMM`, etc.
# Also accept numbered list entries like "1. `SAXPY` - ..."

def extract_superset_ops(path):
    ops_by_section = {}
    current_section = "BLAS_L1"

    def section_for(line):
        if "## BLAS LEVEL 1" in line: return "blas_l1"
        if "## BLAS LEVEL 2" in line: return "blas_l2"
        if "## BLAS LEVEL 3" in line: return "blas_l3"
        if "DRIVER ROUTINES" in line: return "lapack_drivers"
        if "COMPUTATIONAL ROUTINES" in line: return "lapack_computational"
        if "AUXILIARY ROUTINES" in line: return "lapack_auxiliary"
        if "SPARSE BLAS" in line: return "sparse"
        if "FFT" in line: return "fft"
        if "DNN" in line or "DEEP LEARNING" in line: return "dnn"
        if "STATISTICS" in line: return "stats"
        if "SPARSE ITERATIVE" in line: return "sparse_iterative"
        return None

    with open(path, encoding="utf-8") as f:
        for line in f:
            sec = section_for(line)
            if sec:
                current_section = sec
            # Find operation names: backtick-wrapped all-caps identifiers
            # e.g. `SAXPY`, `SGEMM`, `SGETRF`, `SLA_GBAMV`
            matches = re.findall(r'`([A-Z][A-Z0-9_]+)`', line)
            for m in matches:
                # Filter out non-operation names (headers, constants, etc.)
                # Operations are typically 3-8 chars, sometimes with numbers
                if len(m) >= 3 and not m.startswith("FB_") and not m.startswith("CMAKE") \
                        and m not in ("BLAS", "LAPACK", "NULL", "ON", "OFF", "TRUE",
                                      "FALSE", "CBLAS", "FORTRAN", "REF", "COUNT",
                                      "PASS", "FAIL", "TODO", "NOTE", "API",
                                      "LLD", "MKL", "AOCL", "BLIS", "OpenBLAS",
                                      "NVIDIA", "AMD", "GPU", "CPU", "CSR", "CSC",
                                      "COO", "BSR", "ELL"):
                    ops_by_section.setdefault(current_section, set()).add(m.lower())

    return ops_by_section

# ── 2. Collect all existing tests ────────────────────────────────────────────

def collect_test_ops():
    test_dir_map = {
        "blas_l1":               os.path.join(ROOT, "tests", "blas_l1"),
        "blas_l2":               os.path.join(ROOT, "tests", "blas_l2"),
        "blas_l3":               os.path.join(ROOT, "tests", "blas_l3"),
        "fft":                   os.path.join(ROOT, "tests", "fft"),
        "lapack_drivers":        os.path.join(ROOT, "tests", "lapack_drivers"),
        "lapack_computational":  os.path.join(ROOT, "tests", "lapack_computational"),
        "lapack_auxiliary":      os.path.join(ROOT, "tests", "lapack_auxiliary"),
    }
    tested = set()  # all ops with at least one test (any category)
    by_cat = {}
    for cat, d in test_dir_map.items():
        by_cat[cat] = set()
        if not os.path.isdir(d):
            continue
        for f in os.listdir(d):
            if f.startswith("test_") and f.endswith(".c"):
                name = f[5:-2]        # strip test_ and .c
                if name.endswith("_basic"):
                    name = name[:-6]
                op = name.lower()
                by_cat[cat].add(op)
                tested.add(op)
    return tested, by_cat

# ── 3. Map superset ops to LAPACK categories we care about ───────────────────

LAPACK_CATS = {"lapack_drivers", "lapack_computational", "lapack_auxiliary"}
BLAS_CATS   = {"blas_l1", "blas_l2", "blas_l3"}

def run():
    print("Extracting operations from superset...")
    superset_ops = extract_superset_ops(SUPERSET)
    
    print("Collecting existing tests...")
    all_tested, tested_by_cat = collect_test_ops()

    # All standard LAPACK ops go into their respective bucket.
    # BLAS ops go into respective bucket.
    print("\n=== SUPERSET OPERATIONS EXTRACTED ===")
    for sec, ops in sorted(superset_ops.items()):
        print(f"  {sec}: {len(ops)} ops")

    print("\n=== EXISTING TESTS ===")
    for cat, ops in sorted(tested_by_cat.items()):
        print(f"  {cat}: {len(ops)} op names with tests")

    # Find missing
    print("\n=== MISSING TESTS (superset ops with no corresponding test file) ===")
    total_missing = 0
    missing_by_cat = {}
    
    # We check: does any test directory contain a test file for this op?
    for sec, ops in sorted(superset_ops.items()):
        missing = []
        for op in sorted(ops):
            if op not in all_tested:
                missing.append(op)
        if missing:
            missing_by_cat[sec] = missing
            print(f"\n  [{sec}] {len(missing)} missing:")
            for m in missing:
                print(f"    {m}")
            total_missing += len(missing)
    
    print(f"\nTOTAL MISSING: {total_missing}")
    return missing_by_cat

if __name__ == "__main__":
    missing = run()
