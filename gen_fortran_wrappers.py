"""
gen_fortran_wrappers.py
Parse test files to get Fortran-convention extern declarations,
then append FBR_EXPORT wrappers to the corresponding source files.
"""
import os
import re

PROJECT = os.path.dirname(__file__)
TESTS_DIR = os.path.join(PROJECT, "tests", "blas_l1")
L1_DIR = os.path.join(PROJECT, "src", "blas", "level1")

# Missing symbols that need wrappers
MISSING = {
    'caxpy_', 'cbatch_', 'ccopy_', 'cmask_', 'crange_', 'cranges_',
    'crot_', 'crotg_', 'cscal_', 'csrot_', 'csscal_', 'cstride_', 'cswap_', 'cvec_op_',
    'daxpy_', 'dbatch_', 'dcopy_', 'dmask_', 'drange_', 'dranges_',
    'drot_', 'drotg_', 'drotm_', 'drotmg_', 'dscal_', 'dstride_', 'dswap_', 'dvec_op_',
    'saxpy_', 'sbatch_', 'scopy_', 'smask_', 'srange_', 'sranges_',
    'srot_', 'srotg_', 'srotm_', 'srotmg_', 'sscal_', 'sstride_', 'sswap_', 'svec_op_',
    'zaxpy_', 'zbatch_', 'zcopy_', 'zdrot_', 'zdscal_',
    'zmask_', 'zrange_', 'zranges_', 'zrot_', 'zrotg_', 'zscal_', 'zstride_', 'zswap_', 'zvec_op_',
}

# Map from Fortran symbol -> source file stem
# Derived by stripping trailing _
def get_src_stem(sym):
    return sym.rstrip('_')  # e.g. cbatch_ -> cbatch

# Parse extern declaration from test file
def parse_extern(test_file):
    """Return list of (sym_name, full_decl_text) from extern declarations."""
    with open(test_file, encoding='utf-8') as f:
        content = f.read()
    results = []
    # Match extern ... until ;
    for m in re.finditer(r'extern\s+([\s\S]+?);', content):
        decl = m.group(1).strip()
        # Extract function name
        nm = re.search(r'(\w+)\s*\(', decl)
        if nm:
            results.append((nm.group(1), decl))
    return results


# Parse argument list to generate a Fortran wrapper body
def gen_wrapper(sym, decl):
    """Generate FBR_EXPORT Fortran-convention wrapper from an extern declaration.
    
    The declaration looks like:
      void cbatch_(const int *n, const float _Complex *alpha, ...)
    or
      float _Complex cdotc_(...)
    
    Returns (return_type, param_list, call_args) tuple.
    """
    # Extract return type and params
    # e.g.: void caxpy_(int *n, const float _Complex *alpha, ...)
    m = re.match(r'^(.+?)\s+(\w+_)\s*\((.+)\)\s*$', decl, re.DOTALL)
    if not m:
        return None
    ret_type = m.group(1).strip()
    fname = m.group(2)
    params_raw = m.group(3).strip()

    # Parse individual params: split by comma respecting pointer nesting
    # Simple approach: split by comma not inside parens
    params = []
    depth = 0
    cur = []
    for ch in params_raw:
        if ch == '(':
            depth += 1
            cur.append(ch)
        elif ch == ')':
            depth -= 1
            cur.append(ch)
        elif ch == ',' and depth == 0:
            params.append(''.join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if cur:
        params.append(''.join(cur).strip())

    # For each param, determine if it's a pointer-to-scalar (needs deref) or array
    # Scalars passed by pointer: int*, float*, double*, complex*
    # But arrays are also pointers — we need to distinguish:
    #   - Parameters named n, incx, incy, lda, batch_count, trans, etc. are scalars
    #   - Parameters named x, y, a, b etc. are arrays
    
    # Strategy: if param type is const T* or T* and param name suggests scalar -> deref
    # Otherwise pass through
    
    scalar_names_pattern = re.compile(
        r'^(?:n|n_ptr|m|k|lda|ldb|ldc|ldx|ldab|lwork|info|batch_count?|'
        r'inc[xyz]?|inc[xyz]_ptr|n1|n2|mode|pivot|piv|p|'
        r'alpha|beta|c|s|param|sb|scale|'
        r'trans|uplo|side|diag|norm|'
        r'jobs?v?[udq]?r?[lr]?|'
        r'[mM]atrix_layout|order|order_ptr)$',
        re.IGNORECASE
    )
    
    decl_parts = []   # param declarations for wrapper signature  
    call_parts = []   # arguments for the inner call
    
    for param in params:
        param = param.strip()
        if not param or param == 'void':
            continue
        
        # Extract the parameter name (last word)
        pname_m = re.search(r'(\w+)\s*$', param.rstrip())
        if not pname_m:
            decl_parts.append(param)
            call_parts.append('???')
            continue
        pname = pname_m.group(1)
        
        # Check if it's a pointer
        is_ptr = '*' in param
        
        # Is this a pointer-to-scalar (int*, float*, double*  but NOT array)?
        # We dereference if:
        #   1. The param is a pointer
        #   2. The logical name matches our scalar list
        is_scalar_ptr = is_ptr and scalar_names_pattern.match(pname)
        
        if is_scalar_ptr:
            call_parts.append(f'*{pname}')
        else:
            call_parts.append(pname)
        
        decl_parts.append(param)
    
    # Build a mapped cblas name for the inner call
    # e.g. daxpy_ -> cblas_daxpy or daxpy_ref
    stem = sym.rstrip('_')
    
    # Check what inner function is available — prefer _ref version
    # We'll call the _ref function directly (no cblas_, no arg reorder needed)
    # Actually, the safest is to call cblas_X which is already exported
    # But cblas_X may have different arg order for complex operations.
    # Let's call stem_ref() directly.
    inner = f'{stem}_ref'
    
    call_args_str = ', '.join(call_parts)
    params_str = ', '.join(decl_parts)
    
    if ret_type == 'void':
        body = f'    {inner}({call_args_str});'
    else:
        body = f'    return {inner}({call_args_str});'
    
    wrapper = (
        f'\nFBR_EXPORT {ret_type} {sym}({params_str}) {{\n'
        f'{body}\n'
        f'}}\n'
    )
    return wrapper, inner, stem


def main():
    # Map each missing symbol to its test file
    added = 0
    skipped = []
    
    for sym in sorted(MISSING):
        stem = get_src_stem(sym)
        
        # Find test file
        test_file = os.path.join(TESTS_DIR, f"test_{stem}_basic.c")
        if not os.path.isfile(test_file):
            # Try alternate: some stems map differently
            skipped.append(f"{sym}: no test file {test_file}")
            continue
        
        # Find source file
        src_file = os.path.join(L1_DIR, f"{stem}.c")
        if not os.path.isfile(src_file):
            skipped.append(f"{sym}: no source file {src_file}")
            continue
        
        # Parse extern declaration
        externs = parse_extern(test_file)
        decl = None
        for (name, d) in externs:
            if name == sym:
                decl = d
                break
        if not decl:
            skipped.append(f"{sym}: extern declaration not found in {test_file}")
            continue
        
        # Generate wrapper
        result = gen_wrapper(sym, decl)
        if not result:
            skipped.append(f"{sym}: could not parse declaration: {decl[:60]}")
            continue
        wrapper, inner_fn, stem2 = result
        
        # Read source file to check if inner function exists
        with open(src_file, encoding='utf-8') as f:
            src_content = f.read()
        
        # Check with word-boundary: avoid matching sym as part of sym_ref
        if re.search(r'\b' + re.escape(sym) + r'\s*\(', src_content):
            skipped.append(f"{sym}: already in {os.path.basename(src_file)}")
            continue
        
        if inner_fn not in src_content and f'cblas_{stem2}' not in src_content:
            skipped.append(f"{sym}: inner function '{inner_fn}' not found in {os.path.basename(src_file)}")
            continue
        
        # If inner function is not _ref, adjust
        if inner_fn not in src_content:
            # Use cblas_ variant instead — but it has different arg types
            # Fall back to calling the cblas_ function directly — extract its call
            wrapper_adj = wrapper.replace(f'{inner_fn}(', f'cblas_{stem2}(')
            wrapper = wrapper_adj
        
        # Append wrapper to source file
        with open(src_file, 'a', encoding='utf-8') as f:
            f.write(wrapper)
        
        print(f"  Added {sym} wrapper to {os.path.basename(src_file)}")
        added += 1
    
    print(f"\nAdded {added} wrappers.")
    if skipped:
        print(f"\nSkipped/issues ({len(skipped)}):")
        for s in skipped:
            print(f"  {s}")


if __name__ == "__main__":
    main()
