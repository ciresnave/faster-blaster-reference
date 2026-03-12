"""
gen_fortran_wrappers_v2.py
1. Remove existing generated wrappers (those appended in v1 that may be wrong)
2. Re-generate correct Fortran wrappers using _ref function signatures to
   determine which arguments need dereferencing.
"""
import os
import re

PROJECT = os.path.dirname(__file__)
TESTS_DIR = os.path.join(PROJECT, "tests", "blas_l1")
L1_DIR = os.path.join(PROJECT, "src", "blas", "level1")

MISSING = {
    'caxpy_','cbatch_','ccopy_','cmask_','crange_','cranges_',
    'crot_','crotg_','cscal_','csrot_','csscal_','cstride_','cswap_','cvec_op_',
    'daxpy_','dbatch_','dcopy_','dmask_','drange_','dranges_',
    'drot_','drotg_','drotm_','drotmg_','dscal_','dstride_','dswap_','dvec_op_',
    'saxpy_','sbatch_','scopy_','smask_','srange_','sranges_',
    'srot_','srotg_','srotm_','srotmg_','sscal_','sstride_','sswap_','svec_op_',
    'zaxpy_','zbatch_','zcopy_','zdrot_','zdscal_',
    'zmask_','zrange_','zranges_','zrot_','zrotg_','zscal_','zstride_','zswap_','zvec_op_',
}


def split_params(params_str):
    """Split comma-separated parameter list, respecting nesting."""
    params = []
    depth = 0
    cur = []
    for ch in params_str:
        if ch in '([':
            depth += 1
            cur.append(ch)
        elif ch in ')]':
            depth -= 1
            cur.append(ch)
        elif ch == ',' and depth == 0:
            params.append(''.join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if cur:
        params.append(''.join(cur).strip())
    return [p for p in params if p]


def parse_func_sig(sig_str):
    """
    Parse a function signature string like:
      'void caxpy_ref(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy)'
    Returns (ret_type, func_name, [(type_str, name_str, is_ptr)])
    """
    # Match: return_type func_name(params)
    m = re.match(r'^([\w\s*_]+?)\s+(\w+)\s*\((.+)\)$', sig_str.strip(), re.DOTALL)
    if not m:
        return None
    ret = m.group(1).strip()
    name = m.group(2).strip()
    params = split_params(m.group(3))
    
    result_params = []
    for p in params:
        p = p.strip()
        if not p or p == 'void':
            continue
        # Extract name (last token)
        pname_m = re.search(r'(\w+)\s*$', p.rstrip())
        pname = pname_m.group(1) if pname_m else '?'
        is_ptr = '*' in p
        result_params.append((p, pname, is_ptr))
    
    return ret, name, result_params


def remove_generated_wrappers(src_content, sym):
    """Remove previously appended FBR_EXPORT <ret> sym(...) { ... } blocks."""
    pattern = re.compile(
        r'\n\nFBR_EXPORT\s+[^\n]+\b' + re.escape(sym) + r'\s*\([^)]*\)\s*\{[^}]*\}\n',
        re.DOTALL
    )
    cleaned = pattern.sub('', src_content)
    return cleaned


def gen_wrapper(sym, extern_sig, ref_sig):
    """
    Generate a correct Fortran wrapper.
    extern_sig: the declaration from the test file (what Fortran signature should look like)
    ref_sig: the _ref function signature (what args are by-value vs pointer)
    """
    ext = parse_func_sig(extern_sig)
    ref = parse_func_sig(ref_sig)
    
    if not ext:
        return None, f"could not parse extern: {extern_sig[:60]}"
    
    ext_ret, ext_name, ext_params = ext
    
    if ref:
        # Use ref signature to determine which args need deref
        _, ref_name, ref_params = ref
        # Match by position
        call_args = []
        for i, (etype, ename, eis_ptr) in enumerate(ext_params):
            if i < len(ref_params):
                rtype, rname, ris_ptr = ref_params[i]
                # If ref arg is NOT a pointer but extern arg IS a pointer: deref
                if eis_ptr and not ris_ptr:
                    call_args.append(f'*{ename}')
                else:
                    call_args.append(ename)
            else:
                # Extra arg (shouldn't happen normally)
                call_args.append(ename)
        inner_call = f'{ref_name}({", ".join(call_args)})'
    else:
        # No ref signature — fall back to simple deref of int* and scalar* args
        call_args = []
        for etype, ename, eis_ptr in ext_params:
            # Heuristic: deref if pointer and type is int, float, double, or complex scalar
            # Don't deref array names (x, y, a, b, c, ap, ...)
            arr_names = re.compile(r'^(?:x|y|a|b|c|ap|ab|bp|cp|dx|dy|sx|sy|cx|cy|zx|zy|param|param_ptr|s_ptr)$', re.I)
            if eis_ptr and not arr_names.match(ename):
                call_args.append(f'*{ename}')
            else:
                call_args.append(ename)
        stem = sym.rstrip('_')
        inner_call = f'{stem}_ref({", ".join(call_args)})'
    
    # Build parameter string for declaration
    params_str = ', '.join(etype for etype, _, _ in ext_params)
    # Actually use original from extern (full with names)
    params_with_names = ', '.join(etype for etype, _, _ in ext_params)
    
    # Reconstruct clean declaration from extern params (with type+name)
    params_decl = ', '.join(ext_params[i][0] for i in range(len(ext_params)))
    
    if ext_ret == 'void':
        body = f'    {inner_call};'
    else:
        body = f'    return {inner_call};'
    
    code = (
        f'\nFBR_EXPORT {ext_ret} {sym}({params_decl}) {{\n'
        f'{body}\n'
        f'}}\n'
    )
    return code, None


def find_ref_sig(src_content, stem):
    """Find the _ref function signature in the source file."""
    # Try stem_ref
    pat = re.compile(
        r'(?:static\s+inline\s+|BLAS_L1_KERNEL\s+|static\s+)?'
        r'([\w\s*_]+?)\s+(' + re.escape(stem) + r'_ref)\s*\(([^)]+)\)',
        re.MULTILINE
    )
    m = pat.search(src_content)
    if m:
        ret = m.group(1).strip()
        name = m.group(2).strip()
        params = m.group(3).strip()
        return f'{ret} {name}({params})'
    return None


def main():
    added = 0
    skipped = []
    
    for sym in sorted(MISSING):
        stem = sym.rstrip('_')
        
        test_file = os.path.join(TESTS_DIR, f"test_{stem}_basic.c")
        src_file = os.path.join(L1_DIR, f"{stem}.c")
        
        if not os.path.isfile(test_file):
            skipped.append(f"{sym}: no test file")
            continue
        if not os.path.isfile(src_file):
            skipped.append(f"{sym}: no src file")
            continue
        
        # Read source
        with open(src_file, encoding='utf-8') as f:
            src_content = f.read()
        
        # Remove any previously generated wrappers
        cleaned = remove_generated_wrappers(src_content, sym)
        
        # Check if sym already exists (as a real definition, not just ref)
        if re.search(r'\b' + re.escape(sym) + r'\s*\(', cleaned):
            # Already defined (may be legitimate)
            skipped.append(f"{sym}: already properly defined in {stem}.c")
            # Still rewrite if we cleaned something
            if cleaned != src_content:
                with open(src_file, 'w', encoding='utf-8') as f:
                    f.write(cleaned)
            continue
        
        # Read extern declaration from test file
        with open(test_file, encoding='utf-8') as f:
            test_content = f.read()
        
        extern_decl = None
        for m in re.finditer(r'extern\s+([\s\S]+?);', test_content):
            decl = m.group(1).strip()
            nm = re.search(r'(\w+)\s*\(', decl)
            if nm and nm.group(1) == sym:
                extern_decl = decl
                break
        
        if not extern_decl:
            # Update source (cleanup) even if we can't add wrapper
            if cleaned != src_content:
                with open(src_file, 'w', encoding='utf-8') as f:
                    f.write(cleaned)
            skipped.append(f"{sym}: no extern in test file")
            continue
        
        # Find _ref signature
        ref_sig = find_ref_sig(src_content, stem)
        
        # Generate wrapper
        wrapper, err = gen_wrapper(sym, extern_decl, ref_sig)
        if err:
            if cleaned != src_content:
                with open(src_file, 'w', encoding='utf-8') as f:
                    f.write(cleaned)
            skipped.append(f"{sym}: {err}")
            continue
        
        # Append wrapper
        with open(src_file, 'w', encoding='utf-8') as f:
            f.write(cleaned + wrapper)
        
        print(f"  Added {sym} to {stem}.c (inner={ref_sig[:40] if ref_sig else 'heuristic'})")
        added += 1
    
    print(f"\nAdded: {added}, Skipped: {len(skipped)}")
    for s in skipped:
        print(f"  {s}")


if __name__ == "__main__":
    main()
