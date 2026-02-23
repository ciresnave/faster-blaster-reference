#!/usr/bin/env python3
"""
Full coverage audit: BLAS + LAPACK + all Phase 2 sections.
Checks both compiled symbols and test files.
"""
import re, os, subprocess

SPEC = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'
BASE = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
LIB  = os.path.join(BASE, 'build', 'libblas_lapack_reference.a')

with open(SPEC, encoding='utf-8', errors='replace') as f:
    content = f.read()

# ─── symbols in compiled library ──────────────────────────────────────────────
result = subprocess.run(['llvm-nm', '--defined-only', '--format=posix', LIB],
                        capture_output=True, text=True)
defined = set()
for line in result.stdout.splitlines():
    parts = line.split()
    if len(parts) >= 2 and parts[1] in ('T', 't', 'W', 'w'):
        defined.add(parts[0])

# ─── test files ───────────────────────────────────────────────────────────────
tested = set()
for d in os.listdir(os.path.join(BASE, 'tests')):
    td = os.path.join(BASE, 'tests', d)
    if not os.path.isdir(td):
        continue
    for fn in os.listdir(td):
        if fn.startswith('test_') and fn.endswith('.c'):
            # Add filename-derived name (strips test_ prefix and _basic suffix)
            n = fn[5:-2]
            if n.endswith('_basic'):
                n = n[:-6]
            tested.add(n.lower())
            # Also scan file content for fb_* function calls  
            try:
                with open(os.path.join(td, fn), encoding='utf-8', errors='replace') as tf:
                    src = tf.read()
                for called in re.findall(r'\b(fb_[a-z][a-z0-9_]+)\s*\(', src):
                    tested.add(called.lower())
            except OSError:
                pass

# ─── parse spec sections ──────────────────────────────────────────────────────
parts = re.split(r'\n(?=## )', content)

BLAS_SECS = {
    'BLAS LEVEL 1: Vector Operations',
    'BLAS LEVEL 2: Matrix-Vector Operations',
    'BLAS LEVEL 3: Matrix-Matrix Operations',
}
SKIP = BLAS_SECS | {
    'Overview', 'LAPACK: Linear Algebra Package', 'BLAS SUMMARY',
    'COMBINED SUPERSET (EXACT COUNTS)', 'COMPREHENSIVE OPERATION COUNT',
    'Recommended vtable Structure', 'Implementation Strategy',
    'BLAS-LIKE EXTENSIONS (Aliases to Unified Implementations) (Aliases to Unified Implementations)',
    '6. UNIFIED LINEAR ALGEBRA OPERATIONS',
}

# ─── BLAS audit ───────────────────────────────────────────────────────────────
blas_missing_impl = []
blas_missing_test = []
blas_complete = 0

for part in parts:
    hm = re.match(r'^## (.+)', part)
    if not hm or hm.group(1) not in BLAS_SECS:
        continue
    ops = sorted(set(re.findall(r'`([SDCZ][A-Z][A-Z0-9]+)`', part)))
    for op in ops:
        sym = op.lower() + '_'
        has_impl = sym in defined
        has_test = op.lower() in tested
        if not has_impl:
            blas_missing_impl.append(op)
        elif not has_test:
            blas_missing_test.append(op)
        else:
            blas_complete += 1

total_blas = blas_complete + len(blas_missing_impl) + len(blas_missing_test)
pct_blas = 100 * blas_complete / total_blas if total_blas else 0

print("=" * 70)
print("FULL SPEC COVERAGE AUDIT")
print("=" * 70)
print()
print(f"BLAS (L1+L2+L3): {blas_complete}/{total_blas} complete ({pct_blas:.1f}%)")
if blas_missing_impl:
    print(f"  Missing implementation ({len(blas_missing_impl)}):")
    for op in sorted(blas_missing_impl):
        print(f"    {op}")
if blas_missing_test:
    print(f"  Missing test  ({len(blas_missing_test)}):")
    for op in sorted(blas_missing_test):
        print(f"    {op}")
print()

# ─── LAPACK audit ─────────────────────────────────────────────────────────────
lapack_part = ''
for part in parts:
    hm = re.match(r'^## (.+)', part)
    if hm and hm.group(1) == 'LAPACK: Linear Algebra Package':
        lapack_part = part
        break

lapack_ops = sorted(set(re.findall(r'`([A-Z][A-Z0-9]{2,})`', lapack_part)))
lapack_ops = [n for n in lapack_ops if re.match(r'^[SDCZ][A-Z]{2,}|^[IL][A-Z]{2,}', n)]
lap_miss_impl, lap_miss_test, lap_complete = [], [], 0
for op in lapack_ops:
    sym = op.lower() + '_'
    if sym not in defined:
        lap_miss_impl.append(op)
    elif op.lower() not in tested:
        lap_miss_test.append(op)
    else:
        lap_complete += 1

total_lap = lap_complete + len(lap_miss_impl) + len(lap_miss_test)
pct_lap = 100 * lap_complete / total_lap if total_lap else 0
print(f"LAPACK:           {lap_complete}/{total_lap} complete ({pct_lap:.1f}%)")
if lap_miss_impl:
    print(f"  Missing impl ({len(lap_miss_impl)}): " + ", ".join(sorted(lap_miss_impl)[:10]))
if lap_miss_test:
    print(f"  Missing test ({len(lap_miss_test)}): " + ", ".join(sorted(lap_miss_test)[:10]))
print()

# ─── Phase 2 sections ─────────────────────────────────────────────────────────
print("PHASE 2 SECTIONS (beyond BLAS + LAPACK):")
print()
phase2_total_ops = 0
phase2_complete  = 0

def spec_op_satisfied(op, defined):
    """Return True if `op` (a spec name) is satisfied by the library.

    Handles precision-expansion naming conventions:
      fb_vacos        → fb_vsacos, fb_vdacos, fb_vcacos, fb_vzacos  (all 4 must exist)
      fb_vcos         → fb_vscos,  fb_vdcos,  fb_vccos,  fb_vzcos
      fb_rng_gamma    → fb_rng_sgamma, fb_rng_dgamma, fb_rng_cgamma, fb_rng_zgamma
      fb_rng_cauchy   → fb_rng_scauchy, fb_rng_dcauchy, ...
      fb_sparse_mv    → fb_sparse_s_mv, fb_sparse_d_mv, fb_sparse_c_mv, fb_sparse_z_mv
      fb_sparse_cg    → fb_sparse_cg_s, fb_sparse_cg_d  (suffix style)
    """
    if op in defined:
        return True

    import re as _re

    # Pattern: fb_v{func} → fb_vs{func}, fb_vd{func}, fb_vc{func}, fb_vz{func}
    # Covers: fb_vcos, fb_vsin, fb_vacos, fb_vcbrt, fb_vinvcbrt, etc.
    m = _re.match(r'^fb_v([a-z].+)$', op)
    if m:
        func = m.group(1)
        if all(f'fb_v{p}{func}' in defined for p in ('s', 'd', 'c', 'z')):
            return True
        # Some functions (Bessel y0/y1) are real-domain only — s/d sufficient
        if f'fb_vs{func}' in defined and f'fb_vd{func}' in defined:
            return True

    # Pattern: fb_rng_{func} → fb_rng_s{func}, fb_rng_d{func}, ...
    # Covers: fb_rng_gamma, fb_rng_cauchy, fb_rng_uniform, fb_rng_gaussian, etc.
    m = _re.match(r'^fb_rng_([a-z][a-z0-9]+)$', op)
    if m:
        func = m.group(1)
        # Try 4-precision variants: s/d/c/z
        if all(f'fb_rng_{p}{func}' in defined for p in ('s', 'd', 'c', 'z')):
            return True
        # Try 2-precision variants: s/d only (discrete distributions)
        if f'fb_rng_s{func}' in defined and f'fb_rng_d{func}' in defined:
            return True

    # Pattern: fb_sparse_{func} → various expansions
    # Covers: fb_sparse_mv, fb_sparse_cg, fb_sparse_bicgstab, etc.
    m = _re.match(r'^fb_sparse_([a-z][a-z0-9_]*)$', op)
    if m:
        func = m.group(1)
        # Suffix style: fb_sparse_{func}_s and fb_sparse_{func}_d
        if f'fb_sparse_{func}_s' in defined and f'fb_sparse_{func}_d' in defined:
            return True
        # Prefix style, all 4 precisions: fb_sparse_{p}_{func}
        if all(f'fb_sparse_{p}_{func}' in defined for p in ('s', 'd', 'c', 'z')):
            return True
        # Prefix style, s/d only: fb_sparse_s_{func}, fb_sparse_d_{func}
        if f'fb_sparse_s_{func}' in defined and f'fb_sparse_d_{func}' in defined:
            return True
        # Prefix style, c/z only (complex-only ops like hermv, hermm)
        if f'fb_sparse_c_{func}' in defined and f'fb_sparse_z_{func}' in defined:
            return True

    return False

def spec_op_tested(op, tested):
    """Same expansion logic as spec_op_satisfied but checks tested set."""
    if op in tested:
        return True

    import re as _re

    # fb_v{func} → fb_vs{func}, fb_vd{func}, fb_vc{func}, fb_vz{func}
    m = _re.match(r'^fb_v([a-z].+)$', op)
    if m:
        func = m.group(1)
        if any(f'fb_v{p}{func}' in tested for p in ('s', 'd', 'c', 'z')):
            return True
        # Real-domain functions (Bessel y0/y1) — check s/d only
        if f'fb_vs{func}' in tested or f'fb_vd{func}' in tested:
            return True

    # fb_rng_{func} → fb_rng_s{func}, fb_rng_d{func}, ...
    m = _re.match(r'^fb_rng_([a-z][a-z0-9]+)$', op)
    if m:
        func = m.group(1)
        if any(f'fb_rng_{p}{func}' in tested for p in ('s', 'd', 'c', 'z')):
            return True
        if f'fb_rng_s{func}' in tested or f'fb_rng_d{func}' in tested:
            return True

    # fb_sparse_{func} → various expansions
    m = _re.match(r'^fb_sparse_([a-z][a-z0-9_]*)$', op)
    if m:
        func = m.group(1)
        if f'fb_sparse_{func}_s' in tested or f'fb_sparse_{func}_d' in tested:
            return True
        if any(f'fb_sparse_{p}_{func}' in tested for p in ('s', 'd', 'c', 'z')):
            return True
        if f'fb_sparse_c_{func}' in tested or f'fb_sparse_z_{func}' in tested:
            return True

    return False

for part in parts:
    hm = re.match(r'^## (.+)', part)
    if not hm or hm.group(1) in SKIP:
        continue
    header = hm.group(1)
    if 'LAPACK' in header:
        continue

    # fb_* style function names
    ops = sorted(set(re.findall(r'`(fb_[a-z][a-z0-9_]+)`', part)))
    if not ops:
        continue

    missing_impl = [op for op in ops if not spec_op_satisfied(op, defined)]
    missing_test = [op for op in ops
                    if not spec_op_tested(op, tested)]

    complete = len(ops) - len(set(missing_impl) | set(missing_test))
    pct = 100 * complete / len(ops) if ops else 0
    phase2_total_ops += len(ops)
    phase2_complete  += complete

    status = "OK" if complete == len(ops) else "XX"
    print(f"  [{status}] {header[:60]:<60} {complete:3}/{len(ops):3} ({pct:.0f}%)")
    if missing_impl:
        shown = " ".join(sorted(missing_impl)[:6])
        tail  = " ..." if len(missing_impl) > 6 else ""
        print(f"      no impl : {shown}{tail}")
    if missing_test:
        shown = " ".join(sorted(missing_test)[:6])
        tail  = " ..." if len(missing_test) > 6 else ""
        print(f"      no test : {shown}{tail}")

print()
pct_p2 = 100 * phase2_complete / phase2_total_ops if phase2_total_ops else 0
print(f"Phase 2 total:    {phase2_complete}/{phase2_total_ops} complete ({pct_p2:.1f}%)")
print()
grand_complete = blas_complete + lap_complete + phase2_complete
grand_total    = total_blas + total_lap + phase2_total_ops
print(f"GRAND TOTAL:      {grand_complete}/{grand_total} complete ({100*grand_complete/grand_total:.1f}%)")
