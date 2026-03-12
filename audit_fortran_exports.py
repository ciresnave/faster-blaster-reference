"""
audit_fortran_exports.py
Check which Fortran-convention symbols exist in level1 source files,
and whether they have FBR_EXPORT.
"""
import os
import re

L1_DIR = os.path.join(os.path.dirname(__file__), "src", "blas", "level1")

# All symbols needed by tests (from test file analysis)
ALL_NEEDED = [
    # c variants
    'cbatch_', 'caxpy_', 'ccopy_', 'cmask_', 'crange_', 'cranges_',
    'crot_', 'crotg_', 'cscal_', 'csrot_', 'csscal_', 'cstride_', 'cswap_', 'cvec_op_',
    # d variants
    'dasum_', 'daxpy_', 'dbatch_', 'dcopy_', 'ddot_', 'dmask_', 'dmax_', 'dmin_',
    'dnrm2_', 'dprod_', 'drange_', 'dranges_', 'drot_', 'drotg_', 'drotm_', 'drotmg_',
    'dscal_', 'dsdot_', 'dstride_', 'dsum_', 'dswap_', 'dvec_op_', 'dzasum_', 'dznrm2_',
    # i variants
    'icamax_', 'idamax_', 'isamax_', 'izamax_',
    # s variants
    'sasum_', 'saxpy_', 'sbatch_', 'scasum_', 'scnrm2_', 'scopy_', 'sdot_', 'sdsdot_',
    'smask_', 'smax_', 'smin_', 'snrm2_', 'sprod_', 'srange_', 'sranges_',
    'srot_', 'srotg_', 'srotm_', 'srotmg_', 'sscal_', 'sstride_', 'ssum_', 'sswap_', 'svec_op_',
    # z variants
    'zaxpy_', 'zbatch_', 'zcopy_', 'zdotc_', 'zdotu_', 'zdrot_', 'zdscal_',
    'zmask_', 'zmax_', 'zmin_', 'znrm2_', 'zprod_', 'zrange_', 'zranges_',
    'zrot_', 'zrotg_', 'zscal_', 'zstride_', 'zsum_', 'zswap_', 'zvec_op_',
    # cdotc_, cdotu_, cnrm2_ fixed separately
    'cdotc_', 'cdotu_', 'cnrm2_', 'cmax_', 'cmin_', 'cprod_', 'csum_',
]

# Load all source file content, keyed by filename
sources = {}
for fname in os.listdir(L1_DIR):
    if fname.endswith('.c'):
        path = os.path.join(L1_DIR, fname)
        with open(path, encoding='utf-8') as f:
            sources[fname] = f.read()

combined = '\n'.join(sources.values())

missing = []
present_unexported = []
present_exported = []

for sym in sorted(set(ALL_NEEDED)):
    # Check if symbol is defined anywhere (as a function, not just referenced)
    def_pattern = re.compile(r'\b' + re.escape(sym) + r'\s*\(', re.MULTILINE)
    # Check if it appears in any file
    found_in = [fname for fname, content in sources.items() if def_pattern.search(content)]
    
    if not found_in:
        missing.append(sym)
    else:
        # Check if FBR_EXPORT precedes it
        exported = any(
            re.search(r'FBR_EXPORT\s+[^\n]*\b' + re.escape(sym) + r'\s*\(', content)
            for content in sources.values()
        )
        if exported:
            present_exported.append(f"{sym} in {found_in[0]}")
        else:
            present_unexported.append(f"{sym} in {found_in[0]}")

print(f"=== MISSING (no definition at all): {len(missing)} ===")
for s in missing:
    print(f"  {s}")

print(f"\n=== PRESENT but NOT EXPORTED: {len(present_unexported)} ===")
for s in present_unexported:
    print(f"  {s}")

print(f"\n=== PRESENT and EXPORTED: {len(present_exported)} ===")
for s in present_exported[:5]:
    print(f"  {s}")
if len(present_exported) > 5:
    print(f"  ... ({len(present_exported)-5} more)")
