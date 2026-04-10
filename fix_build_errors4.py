#!/usr/bin/env python3
"""Fix remaining 17 compile errors in test_judge_missing.c (Round 4)."""

import re

TEST_FILE = "tests/test_judge_missing.c"

with open(TEST_FILE, "r", encoding="utf-8") as f:
    content = f.read()

original = content
applied = 0

def replace_once(old, new, description):
    global content, applied
    if old in content:
        content = content.replace(old, new, 1)
        applied += 1
        print(f"  APPLIED: {description}")
    else:
        print(f"  NOT FOUND: {description}")

# --------------------------------------------------------------------------
# Fix 1+2: fb_sparse_prune_to_2_4_d — wrong dense API, rewrite to sparse API
replace_once(
    '    TEST_CASE("fb_sparse_prune_to_2_4_d");\n'
    '    {\n'
    '        double A[8] = {1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0};\n'
    '        double A_out[8] = {0};\n'
    '        fb_status_t st = fb_sparse_prune_to_2_4_d(A, 2, 4, A_out);\n'
    '        ASSERT_EQ_INT(0, st, "fb_sparse_prune_to_2_4_d should succeed");\n'
    '    }',

    '    TEST_CASE("fb_sparse_prune_to_2_4_d");\n'
    '    {\n'
    '        int rp[3]={0,1,2}; int ci[2]={0,1};\n'
    '        double vals[2]={1.0,2.0};\n'
    '        fb_sparse_mat_t *mat=NULL, *pruned=NULL;\n'
    '        fb_sparse_d_create_csr(&mat,2,2,2,rp,ci,vals);\n'
    '        fb_status_t st = fb_sparse_prune_to_2_4_d(&pruned, mat);\n'
    '        ASSERT_EQ_INT(0, st, "fb_sparse_prune_to_2_4_d should succeed");\n'
    '        if (mat) fb_sparse_destroy(mat);\n'
    '        if (pruned) fb_sparse_destroy(pruned);\n'
    '    }',

    "fb_sparse_prune_to_2_4_d: rewrite to sparse API"
)

# Fix 3+4: fb_sparse_prune_to_2_4_s — wrong dense API, rewrite to sparse API
replace_once(
    '    TEST_CASE("fb_sparse_prune_to_2_4_s");\n'
    '    {\n'
    '        float A[8] = {1,2,3,4,5,6,7,8};\n'
    '        float A_out[8] = {0};\n'
    '        fb_status_t st = fb_sparse_prune_to_2_4_s(A, 2, 4, A_out);\n'
    '        ASSERT_EQ_INT(0, st, "fb_sparse_prune_to_2_4_s should succeed");\n'
    '    }',

    '    TEST_CASE("fb_sparse_prune_to_2_4_s");\n'
    '    {\n'
    '        int rp[3]={0,1,2}; int ci[2]={0,1};\n'
    '        float vals[2]={1.0f,2.0f};\n'
    '        fb_sparse_mat_t *mat=NULL, *pruned=NULL;\n'
    '        fb_sparse_s_create_csr(&mat,2,2,2,rp,ci,vals);\n'
    '        fb_status_t st = fb_sparse_prune_to_2_4_s(&pruned, mat);\n'
    '        ASSERT_EQ_INT(0, st, "fb_sparse_prune_to_2_4_s should succeed");\n'
    '        if (mat) fb_sparse_destroy(mat);\n'
    '        if (pruned) fb_sparse_destroy(pruned);\n'
    '    }',

    "fb_sparse_prune_to_2_4_s: rewrite to sparse API"
)

# --------------------------------------------------------------------------
# Fix 5-8: fb_sparse_qmr_* — append NULL, NULL (6→8 args)
replace_once(
    "fb_sparse_qmr_c(mat, 2, x, b, 20, 1e-4f);",
    "fb_sparse_qmr_c(mat, 2, x, b, 20, 1e-4f, NULL, NULL);",
    "fb_sparse_qmr_c: add NULL, NULL"
)
replace_once(
    "fb_sparse_qmr_d(mat, 2, x, b, 20, 1e-8);",
    "fb_sparse_qmr_d(mat, 2, x, b, 20, 1e-8, NULL, NULL);",
    "fb_sparse_qmr_d: add NULL, NULL"
)
replace_once(
    "fb_sparse_qmr_s(mat, 2, x, b, 20, 1e-4f);",
    "fb_sparse_qmr_s(mat, 2, x, b, 20, 1e-4f, NULL, NULL);",
    "fb_sparse_qmr_s: add NULL, NULL"
)
replace_once(
    "fb_sparse_qmr_z(mat, 2, x, b, 20, 1e-8);",
    "fb_sparse_qmr_z(mat, 2, x, b, 20, 1e-8, NULL, NULL);",
    "fb_sparse_qmr_z: add NULL, NULL"
)

# --------------------------------------------------------------------------
# Fix 9-12: fb_sparse_tfqmr_* — append second NULL (7→8 args)
replace_once(
    "fb_sparse_tfqmr_c(mat, 2, x, b, 20, 1e-4f, NULL);",
    "fb_sparse_tfqmr_c(mat, 2, x, b, 20, 1e-4f, NULL, NULL);",
    "fb_sparse_tfqmr_c: add second NULL"
)
replace_once(
    "fb_sparse_tfqmr_d(mat, 2, x, b, 20, 1e-8, NULL);",
    "fb_sparse_tfqmr_d(mat, 2, x, b, 20, 1e-8, NULL, NULL);",
    "fb_sparse_tfqmr_d: add second NULL"
)
replace_once(
    "fb_sparse_tfqmr_s(mat, 2, x, b, 20, 1e-4f, NULL);",
    "fb_sparse_tfqmr_s(mat, 2, x, b, 20, 1e-4f, NULL, NULL);",
    "fb_sparse_tfqmr_s: add second NULL"
)
replace_once(
    "fb_sparse_tfqmr_z(mat, 2, x, b, 20, 1e-8, NULL);",
    "fb_sparse_tfqmr_z(mat, 2, x, b, 20, 1e-8, NULL, NULL);",
    "fb_sparse_tfqmr_z: add second NULL"
)

# --------------------------------------------------------------------------
# Fix 13: fb_tensor_hadamard_d — swap args: alpha, A, B, beta (not alpha, A, beta, B)
# Signature: (ndim, shape, alpha, A, B, beta, C)
# Test has:  (2, shape, 1.0, A, 1.0, B, C)  — wrong, 5th arg is double 1.0 for const double *B
# Fix:       (2, shape, 1.0, A, B, 1.0, C)
replace_once(
    "fb_tensor_hadamard_d(2, shape, 1.0, A, 1.0, B, C);",
    "fb_tensor_hadamard_d(2, shape, 1.0, A, B, 1.0, C);",
    "fb_tensor_hadamard_d: fix arg order (swap 1.0 and B)"
)

# --------------------------------------------------------------------------
# Fix 14: fb_tensor_reduce_sum_d — add n_axes and axes array
# Signature: (ndim, shape, input, n_axes, axes, output) — 6 args
# Test has:  (2, shape, A, 0, out) — 5 args, missing axes
# Fix:       (2, shape, A, 1, (int[]){0}, out)
replace_once(
    "fb_tensor_reduce_sum_d(2, shape, A, 0, out);",
    "fb_tensor_reduce_sum_d(2, shape, A, 1, (int[]){0}, out);",
    "fb_tensor_reduce_sum_d: fix args (add n_axes=1, axes={0})"
)

# --------------------------------------------------------------------------
# Fix 15: fb_tensor_ttm_d — add alpha and beta scalars
# Signature: (ndim, shape, alpha, A, M, mode, new_dim, beta, C) — 9 args
# Test has:  (3, shape, A, M, 1, 2, out) — 7 args, missing alpha and beta
# Fix:       (3, shape, 1.0, A, M, 1, 2, 0.0, out)
replace_once(
    "fb_tensor_ttm_d(3, shape, A, M, 1, 2, out);",
    "fb_tensor_ttm_d(3, shape, 1.0, A, M, 1, 2, 0.0, out);",
    "fb_tensor_ttm_d: add alpha=1.0 and beta=0.0"
)

# --------------------------------------------------------------------------
# Fix 16: fb_tensor_ttv_d — add alpha and beta scalars
# Signature: (ndim, shape, alpha, A, v, mode, beta, C) — 8 args
# Test has:  (3, shape, A, v, 2, out) — 6 args, missing alpha and beta
# Fix:       (3, shape, 1.0, A, v, 2, 0.0, out)
replace_once(
    "fb_tensor_ttv_d(3, shape, A, v, 2, out);",
    "fb_tensor_ttv_d(3, shape, 1.0, A, v, 2, 0.0, out);",
    "fb_tensor_ttv_d: add alpha=1.0 and beta=0.0"
)

# --------------------------------------------------------------------------
# Fix 17: fb_tensor_tucker_decomp — remove extra max_iter, tol, fix &cores -> cores
# Signature: (tensor, shape, ranks, core, factors) — 5 args
# Test has:  (T, shape, ranks, 5, 1e-3f, &cores, factors) — 7 args
# Fix:       (T, shape, ranks, cores, factors)
replace_once(
    "fb_tensor_tucker_decomp(T, shape, ranks, 5, 1e-3f, &cores, factors);",
    "fb_tensor_tucker_decomp(T, shape, ranks, cores, factors);",
    "fb_tensor_tucker_decomp: remove max_iter/tol, fix &cores->cores"
)

# Fix 18: fb_tensor_tucker_decomp_d — same pattern
# Signature: (tensor, shape, ranks, core, factors) — 5 args
# Test has:  (T, shape, ranks, 5, 1e-6, &cores, factors) — 7 args
# Fix:       (T, shape, ranks, cores, factors)
replace_once(
    "fb_tensor_tucker_decomp_d(T, shape, ranks, 5, 1e-6, &cores, factors);",
    "fb_tensor_tucker_decomp_d(T, shape, ranks, cores, factors);",
    "fb_tensor_tucker_decomp_d: remove max_iter/tol, fix &cores->cores"
)

# --------------------------------------------------------------------------
print(f"\nTotal applied: {applied}/18")

if content != original:
    with open(TEST_FILE, "w", encoding="utf-8") as f:
        f.write(content)
    print("File written.")
else:
    print("No changes made.")
