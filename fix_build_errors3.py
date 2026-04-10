#!/usr/bin/env python3
"""fix_build_errors3.py — Third-pass fixes."""

TESTFILE = "tests/test_judge_missing.c"

with open(TESTFILE, "r", encoding="utf-8") as f:
    src = f.read()

fix_count = 0

def replace_once(old, new):
    global src, fix_count
    if old in src:
        src = src.replace(old, new, 1)
        fix_count += 1
        return True
    else:
        print(f"  [!] NOT FOUND: {old[:80].replace(chr(10),'|')!r}")
        return False

# ─────────────────────────────────────────────────────────────────
# 1. Add missing precision-related extern declarations to the
#    locals block we added in fix_build_errors2.py
# ─────────────────────────────────────────────────────────────────
PREC_ANCHOR = "extern double fb_precision_compare"
PREC_EXTRAS = """\
extern void fb_gmp_version(int *major, int *minor, int *patch);
extern void fb_mpfr_version(int *major, int *minor, int *patch);
extern fb_operation_config_t fb_operation_config_default(int precision);
extern fb_operation_config_t fb_operation_config_custom(int precision, unsigned long mpfr_precision);
extern int fb_operation_config_validate(const fb_operation_config_t *config);
"""
if PREC_EXTRAS.strip() not in src:
    src = src.replace(PREC_ANCHOR, PREC_EXTRAS + PREC_ANCHOR, 1)
    fix_count += 1
    print("[+] Added missing precision function externs")

# ─────────────────────────────────────────────────────────────────
# 2. Fix _mm functions: swap n_cols and alpha
#    d_mm: 1.0 → insert 1 before 1.0, remove extra 1 after vB
#    s_mm: 1.0f → same
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1.0, vB, 1, 2, 0.0, C, 2)',
    'fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0, vB, 2, 0.0, C, 2)'
)
replace_once(
    'fb_sparse_s_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1.0f, vB, 1, 2, 0.0f, C, 2)',
    'fb_sparse_s_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0f, vB, 2, 0.0f, C, 2)'
)

# ─────────────────────────────────────────────────────────────────
# 3. Fix _sm functions: insert n_cols before alpha
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_sparse_d_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0, B, 1, 2, X, 2)',
    'fb_sparse_d_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, 1.0, B, 2, X, 2)'
)
replace_once(
    'fb_sparse_s_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f, B, 1, 2, X, 2)',
    'fb_sparse_s_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, 1.0f, B, 2, X, 2)'
)

# ─────────────────────────────────────────────────────────────────
# 4. Fix _trsm functions: insert n_cols before alpha
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_sparse_c_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, MAKE_CFLOAT(1,0), B, 1, 2, X, 2)',
    'fb_sparse_c_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, MAKE_CFLOAT(1,0), B, 2, X, 2)'
)
replace_once(
    'fb_sparse_z_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, MAKE_CDOUBLE(1,0), B, 1, 2, X, 2)',
    'fb_sparse_z_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, MAKE_CDOUBLE(1,0), B, 2, X, 2)'
)
replace_once(
    'fb_sparse_d_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0, B, 1, 2, X, 2)',
    'fb_sparse_d_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, 1.0, B, 2, X, 2)'
)
replace_once(
    'fb_sparse_s_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f, B, 1, 2, X, 2)',
    'fb_sparse_s_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, 1.0f, B, 2, X, 2)'
)

# ─────────────────────────────────────────────────────────────────
# 5. Fix s_syr2k: &C → dense C_arr + ldC (create C_arr)
# ─────────────────────────────────────────────────────────────────
replace_once(
    """\
        fb_sparse_mat_t *A=NULL, *B=NULL, *C=NULL;
        fb_sparse_s_create_csr(&A,2,2,2,rp,ci_arr,vals);
        fb_sparse_s_create_csr(&B,2,2,2,rp,ci_arr,vals);
        fb_status_t st = fb_sparse_s_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0f, 0.0f, &C);
        ASSERT_EQ_INT(0, st, "fb_sparse_s_syr2k should succeed");
        if (A) fb_sparse_destroy(A);
        if (B) fb_sparse_destroy(B);
        if (C) fb_sparse_destroy(C);""",
    """\
        fb_sparse_mat_t *A=NULL, *B=NULL;
        float C_arr[4]={0.0f,0.0f,0.0f,0.0f};
        fb_sparse_s_create_csr(&A,2,2,2,rp,ci_arr,vals);
        fb_sparse_s_create_csr(&B,2,2,2,rp,ci_arr,vals);
        fb_status_t st = fb_sparse_s_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0f, 0.0f, C_arr, 2);
        ASSERT_EQ_INT(0, st, "fb_sparse_s_syr2k should succeed");
        if (A) fb_sparse_destroy(A);
        if (B) fb_sparse_destroy(B);"""
)

# ─────────────────────────────────────────────────────────────────
# 6. Fix d_syr2k: &C → dense C_arr + ldC (create C_arr)
# ─────────────────────────────────────────────────────────────────
replace_once(
    """\
        fb_sparse_mat_t *A=NULL, *B=NULL, *C=NULL;
        fb_sparse_d_create_csr(&A,2,2,2,rp,ci_arr,vals);
        fb_sparse_d_create_csr(&B,2,2,2,rp,ci_arr,vals);
        fb_status_t st = fb_sparse_d_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0, 0.0, &C);
        ASSERT_EQ_INT(0, st, "fb_sparse_d_syr2k should succeed");
        if (A) fb_sparse_destroy(A);
        if (B) fb_sparse_destroy(B);
        if (C) fb_sparse_destroy(C);""",
    """\
        fb_sparse_mat_t *A=NULL, *B=NULL;
        double C_arr[4]={0.0,0.0,0.0,0.0};
        fb_sparse_d_create_csr(&A,2,2,2,rp,ci_arr,vals);
        fb_sparse_d_create_csr(&B,2,2,2,rp,ci_arr,vals);
        fb_status_t st = fb_sparse_d_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0, 0.0, C_arr, 2);
        ASSERT_EQ_INT(0, st, "fb_sparse_d_syr2k should succeed");
        if (A) fb_sparse_destroy(A);
        if (B) fb_sparse_destroy(B);"""
)

# ─────────────────────────────────────────────────────────────────
# 7. Fix s_syrk: &C → C_arr, 2 (C_arr already declared)
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_status_t st = fb_sparse_s_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, 1.0f, 0.0f, &C);',
    'fb_status_t st = fb_sparse_s_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, 1.0f, 0.0f, C_arr, 2);'
)
# remove the if (C) fb_sparse_destroy(C) for s_syrk
replace_once(
    """\
        if (A) fb_sparse_destroy(A);
        if (C) fb_sparse_destroy(C);
    }    TEST_CASE("fb_sparse_s_trsm");""",
    """\
        if (A) fb_sparse_destroy(A);
    }    TEST_CASE("fb_sparse_s_trsm");"""
)

# ─────────────────────────────────────────────────────────────────
# 8. Fix d_syrk: &C → C_arr, 2 (C_arr already declared)
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_status_t st = fb_sparse_d_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, 1.0, 0.0, &C);',
    'fb_status_t st = fb_sparse_d_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, 1.0, 0.0, C_arr, 2);'
)
replace_once(
    """\
        if (A) fb_sparse_destroy(A);
        if (C) fb_sparse_destroy(C);
    }    TEST_CASE("fb_sparse_d_trsm");""",
    """\
        if (A) fb_sparse_destroy(A);
    }    TEST_CASE("fb_sparse_d_trsm");"""
)

# ─────────────────────────────────────────────────────────────────
# 9. Fix fb_sparse_coo_to_csr: remove extra arg (new_ci)
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_status_t st = fb_sparse_coo_to_csr(2, 4, row_ind, col_ind, row_ptr, new_ci);',
    'fb_status_t st = fb_sparse_coo_to_csr(2, 4, row_ind, col_ind, row_ptr);'
)

# ─────────────────────────────────────────────────────────────────
# 10. Fix fb_sparse_csr_to_coo: add missing nnz arg
# ─────────────────────────────────────────────────────────────────
replace_once(
    'fb_status_t st = fb_sparse_csr_to_coo(2, row_ptr, row_ind);',
    'fb_status_t st = fb_sparse_csr_to_coo(2, row_ptr, 4, row_ind);'
)

# ─────────────────────────────────────────────────────────────────
# 11. Fix fb_sparse_fgmres_*: insert restart before x, add NULL NULL
# ─────────────────────────────────────────────────────────────────
FGMRES_VARIANTS = [
    ('fb_sparse_fgmres_c', '1e-4f'),
    ('fb_sparse_fgmres_d', '1e-8'),
    ('fb_sparse_fgmres_s', '1e-4f'),
    ('fb_sparse_fgmres_z', '1e-8'),
]
for func, tol in FGMRES_VARIANTS:
    replace_once(
        f'{func}(mat, 2, x, b, 10, 20, {tol});',
        f'{func}(mat, 2, 10, x, b, 20, {tol}, NULL, NULL);'
    )

with open(TESTFILE, "w", encoding="utf-8") as f:
    f.write(src)

print(f"\nDone. {fix_count} total fixes applied.")
