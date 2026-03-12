#!/usr/bin/env python3
"""Generate triangular solve, balance, equilibration and condition estimate implementations."""

import os

BASE = r"src/lapack/computational"

# ─────────────────────────────────────────────────
# TBTRS  (banded triangular solve)
# ─────────────────────────────────────────────────
TBTRS_TEMPLATE = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} banded triangular solve)
 */
#include <blas_reference.h>
{extra_includes}
LAPACK_KERNEL FBR_EXPORT void {func}_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    {atype} *ab, int *ldab, {atype} *b, int *ldb, int *info) {{
    int nn = *n, kd_val = *kd, nrhs_val = *nrhs;
    int ldab_val = *ldab, ldb_val = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;
    if (kd_val < 0) {{ *info = -5; return; }}

    int is_upper  = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');
    int do_conj   = (*trans == 'C' || *trans == 'c');
    int is_unit   = (*diag == 'U' || *diag == 'u');

    for (int j = 0; j < nrhs_val; j++) {{
        {atype} *bj = &b[j * ldb_val];

        if (is_upper) {{
            if (is_notrans) {{
                /* Upper, no-trans: back substitution column-by-column */
                for (int i = nn - 1; i >= 0; i--) {{
                    if (!is_unit) {{
                        {atype} dval = ab[kd_val + (long)i * ldab_val];
                        {check_singular}
                        bj[i] {divop} dval;
                    }}
                    int imin = (i - kd_val > 0) ? i - kd_val : 0;
                    for (int k = imin; k < i; k++) {{
                        /* A[k,i] = ab[kd + k - i + i*ldab] */
                        bj[k] -= ab[(kd_val + k - i) + (long)i * ldab_val] * bj[i];
                    }}
                }}
            }} else {{
                /* Upper, trans/conj-trans: forward substitution */
                for (int i = 0; i < nn; i++) {{
                    {atype} sum = bj[i];
                    int imax = (i + kd_val < nn - 1) ? i + kd_val : nn - 1;
                    for (int k = i - 1; k >= (i - kd_val > 0 ? i - kd_val : 0); k--) {{
                        {atype} aval = ab[(kd_val + k - i) + (long)i * ldab_val];
                        {conj_aval}
                        sum -= {use_aval} * bj[k];
                    }}
                    (void)imax;
                    if (!is_unit) {{
                        {atype} dval = ab[kd_val + (long)i * ldab_val];
                        {check_singular}
                        sum {divop} dval;
                    }}
                    bj[i] = sum;
                }}
            }}
        }} else {{
            if (is_notrans) {{
                /* Lower, no-trans: forward substitution */
                for (int i = 0; i < nn; i++) {{
                    if (!is_unit) {{
                        {atype} dval = ab[(long)i * ldab_val]; /* row offset 0 = diagonal */
                        {check_singular}
                        bj[i] {divop} dval;
                    }}
                    int imax = (i + kd_val < nn - 1) ? i + kd_val : nn - 1;
                    for (int k = i + 1; k <= imax; k++) {{
                        /* A[k,i] = ab[k-i + i*ldab] for lower */
                        bj[k] -= ab[(k - i) + (long)i * ldab_val] * bj[i];
                    }}
                }}
            }} else {{
                /* Lower, trans/conj-trans: back substitution */
                for (int i = nn - 1; i >= 0; i--) {{
                    {atype} sum = bj[i];
                    int imin = (i - kd_val > 0) ? i - kd_val : 0;
                    for (int k = i + 1; k <= (i + kd_val < nn - 1 ? i + kd_val : nn - 1); k++) {{
                        {atype} aval = ab[(k - i) + (long)i * ldab_val];
                        {conj_aval}
                        sum -= {use_aval} * bj[k];
                    }}
                    (void)imin;
                    if (!is_unit) {{
                        {atype} dval = ab[(long)i * ldab_val];
                        {check_singular}
                        sum {divop} dval;
                    }}
                    bj[i] = sum;
                }}
            }}
        }}
    }}
}}
"""

# ─────────────────────────────────────────────────
# TPTRS  (packed triangular solve)
# ─────────────────────────────────────────────────
TPTRS_TEMPLATE = """\
/**
 * @file {file}
 * @brief Reference implementation of {FUNC} ({desc} packed triangular solve)
 */
#include <blas_reference.h>
{extra_includes}
LAPACK_KERNEL FBR_EXPORT void {func}_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs, {atype} *ap, {atype} *b, int *ldb, int *info) {{
    int nn = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;

    int is_upper  = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');
    int do_conj   = (*trans == 'C' || *trans == 'c');
    int is_unit   = (*diag == 'U' || *diag == 'u');
    (void)do_conj;

    for (int j = 0; j < nrhs_val; j++) {{
        {atype} *bj = &b[j * ldb_val];
        if (is_upper) {{
            if (is_notrans) {{
                /* Upper, no-trans: back substitution */
                for (int i = nn - 1; i >= 0; i--) {{
                    /* AP[i*(i+1)/2 + i] = A[i,i] */
                    if (!is_unit) {{
                        {atype} dval = ap[i * (i + 1) / 2 + i];
                        {check_singular}
                        bj[i] {divop} dval;
                    }}
                    for (int k = 0; k < i; k++) {{
                        /* A[k,i] = AP[i*(i+1)/2 + k] */
                        bj[k] -= ap[i * (i + 1) / 2 + k] * bj[i];
                    }}
                }}
            }} else {{
                /* Upper, trans: forward substitution */
                for (int i = 0; i < nn; i++) {{
                    {atype} sum = bj[i];
                    for (int k = 0; k < i; k++) {{
                        {atype} aval = ap[i * (i + 1) / 2 + k];
                        {conj_aval}
                        sum -= {use_aval} * bj[k];
                    }}
                    if (!is_unit) {{
                        {atype} dval = ap[i * (i + 1) / 2 + i];
                        {check_singular}
                        sum {divop} dval;
                    }}
                    bj[i] = sum;
                }}
            }}
        }} else {{
            /* Lower packed: A[i,j] (i>=j) at AP[j*(2n-j-1)/2 + (i-j)] */
            if (is_notrans) {{
                /* Lower, no-trans: forward substitution */
                int jc = 0;
                for (int i = 0; i < nn; i++) {{
                    {atype} sum = bj[i];
                    for (int k = 0; k < i; k++) {{
                        /* A[i,k] = AP[k*(2n-k-1)/2 + (i-k)] */
                        int kc_ik = k * (2 * nn - k - 1) / 2 + (i - k);
                        {atype} aval = ap[kc_ik];
                        {conj_aval_low}
                        sum -= {use_aval_low} * bj[k];
                    }}
                    if (!is_unit) {{
                        {atype} dval = ap[jc];
                        {check_singular}
                        sum {divop} dval;
                    }}
                    bj[i] = sum;
                    jc += nn - i;
                }}
            }} else {{
                /* Lower, trans: back substitution */
                int jc = nn * (nn + 1) / 2 - 1; /* last element */
                for (int i = nn - 1; i >= 0; i--) {{
                    /* jc = i*(2n-i-1)/2 current column start */
                    jc = i * (2 * nn - i - 1) / 2;
                    if (!is_unit) {{
                        {atype} dval = ap[jc];
                        {check_singular}
                        bj[i] {divop} dval;
                    }}
                    for (int k = i + 1; k < nn; k++) {{
                        {atype} aval = ap[jc + (k - i)];
                        {conj_aval}
                        bj[k] -= {use_aval} * bj[i];
                    }}
                }}
            }}
        }}
    }}
}}
"""

def make_tbtrs(prefix, atype, is_complex):
    desc_map = {'s': 'Single', 'd': 'Double', 'c': 'Complex single', 'z': 'Complex double'}
    desc = desc_map[prefix]
    func = f"{prefix}tbtrs"
    FUNC = func.upper()
    extra = "#include <complex.h>\n" if is_complex else ""
    
    if is_complex:
        conjf = "conjf" if prefix == 'c' else "conj"
        check = f"if (cabs{{{'f' if prefix=='c' else ''}}}(dval) == 0) {{ *info = i + 1; return; }}"
        divop = "/="
        conj_aval = f"        {atype} aval_conj = (*trans == 'C' || *trans == 'c') ? {conjf}(aval) : aval;"
        use_aval = "aval_conj"
        conj_aval_low = f"        {atype} aval_conj = (*trans == 'C' || *trans == 'c') ? {conjf}(aval) : aval;"
        use_aval_low = "aval_conj"
    else:
        check = "if (dval == 0) { *info = i + 1; return; }"
        divop = "/="
        conj_aval = "        /* real: no conjugation needed */"
        use_aval = "aval"
        conj_aval_low = ""
        use_aval_low = "aval"
    
    check_singular = check
    code = TBTRS_TEMPLATE.format(
        file=f"{func}.c", FUNC=FUNC, desc=desc, func=func,
        atype=atype, extra_includes=extra,
        check_singular=check_singular, divop=divop,
        conj_aval=conj_aval, use_aval=use_aval,
        conj_aval_low=conj_aval_low, use_aval_low=use_aval_low
    )
    return code

def make_tptrs(prefix, atype, is_complex):
    desc_map = {'s': 'Single', 'd': 'Double', 'c': 'Complex single', 'z': 'Complex double'}
    desc = desc_map[prefix]
    func = f"{prefix}tptrs"
    FUNC = func.upper()
    extra = "#include <complex.h>\n" if is_complex else ""
    
    if is_complex:
        conjf = "conjf" if prefix == 'c' else "conj"
        check = f"if (cabs{{{'f' if prefix=='c' else ''}}}(dval) == 0) {{ *info = i + 1; return; }}"
        divop = "/="
        conj_aval = f"        {atype} aval_conj = (*trans == 'C' || *trans == 'c') ? {conjf}(aval) : aval;"
        use_aval = "aval_conj"
        conj_aval_low = f"        {atype} aval_conj = (*trans == 'C' || *trans == 'c') ? {conjf}(aval) : aval;"
        use_aval_low = "aval_conj"
    else:
        check = "if (dval == 0) { *info = i + 1; return; }"
        divop = "/="
        conj_aval = "        /* real: no conjugation needed */"
        use_aval = "aval"
        conj_aval_low = ""
        use_aval_low = "aval"
    
    code = TPTRS_TEMPLATE.format(
        file=f"{func}.c", FUNC=FUNC, desc=desc, func=func,
        atype=atype, extra_includes=extra,
        check_singular=check, divop=divop,
        conj_aval=conj_aval, use_aval=use_aval,
        conj_aval_low=conj_aval_low, use_aval_low=use_aval_low
    )
    return code

variants = [
    ('s', 'float', False),
    ('d', 'double', False),
    ('c', 'float _Complex', True),
    ('z', 'double _Complex', True),
]

# Write tbtrs files
for prefix, atype, is_complex in variants:
    fname = os.path.join(BASE, f"{prefix}tbtrs.c")
    code = make_tbtrs(prefix, atype, is_complex)
    with open(fname, 'w') as f:
        f.write(code)
    print(f"Written: {fname}")

# Write tptrs files
for prefix, atype, is_complex in variants:
    fname = os.path.join(BASE, f"{prefix}tptrs.c")
    code = make_tptrs(prefix, atype, is_complex)
    with open(fname, 'w') as f:
        f.write(code)
    print(f"Written: {fname}")

print("Done generating tbtrs/tptrs files")
