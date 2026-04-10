#!/usr/bin/env python3
"""
fix_build_errors.py — Fix compile errors introduced by fix_stubs.py.

Changes:
1. Remove duplicate #include <faster-blaster/precision_types.h> (typedef redefinition)
2. Add extern declarations for functions that exist in .c but not in headers
3. Fix test bodies that call wrong function names or pass wrong arguments
"""

import re

TESTFILE = "tests/test_judge_missing.c"

with open(TESTFILE, "r", encoding="utf-8") as f:
    src = f.read()

orig = src

# ─────────────────────────────────────────────────────────────────
# 1. Remove the duplicate precision_types.h include
# ─────────────────────────────────────────────────────────────────
src = src.replace('#include <faster-blaster/precision_types.h>\n', '')

# ─────────────────────────────────────────────────────────────────
# 2. Add extern declarations for undeclared functions.
#    Insert right before the IEEE-754 externs block.
# ─────────────────────────────────────────────────────────────────
EXTRA_EXTERNS = """\
/* Functions implemented in .c but not declared in public headers */
extern fb_status_t fb_pca_destroy(fb_pca_model_t *model);
extern fb_status_t fb_decision_tree_destroy(fb_tree_model_t *model);
extern fb_status_t fb_spline_find_roots(const fb_spline_t *sp, float *roots, int *n_roots);
extern fb_status_t fb_spline_min_max(const fb_spline_t *sp, float *min_v, float *max_v);
extern fb_status_t fb_stats_moments(const float *x, int n, float *moments, int order);
extern fb_status_t fb_stats_iqr(const float *x, int n, float *iqr_val);
extern fb_mpfr_config_t fb_mpfr_config_high(void);

"""
ANCHOR = "/* IEEE-754 utility externs"
if EXTRA_EXTERNS.strip() not in src:
    src = src.replace(ANCHOR, EXTRA_EXTERNS + ANCHOR, 1)

# ─────────────────────────────────────────────────────────────────
# 3. Fix wrong test bodies (function name or argument mismatches)
# ─────────────────────────────────────────────────────────────────

REPLACEMENTS = [

    # ── fb_agglomerative_clustering ───────────────────────────────
    (
        """\
        float X[6] = {0,0, 1,1, 5,5};
        int labels[3] = {0};
        fb_status_t st = fb_agglomerative_clustering(X, 3, 2, labels, 2);
        ASSERT_EQ_INT(0, st, "fb_agglomerative_clustering should succeed");""",
        """\
        float X[6] = {0,0, 1,1, 5,5};
        int labels[3] = {0};
        fb_status_t st = fb_agglomerative_fit(X, 3, 2, 2, 0, labels);
        ASSERT_EQ_INT(0, st, "fb_agglomerative_fit should succeed");"""
    ),

    # ── fb_hierarchical_clustering ────────────────────────────────
    (
        """\
        float X[6] = {0,0, 0.1f,0, 5,5};
        int labels[3] = {0};
        fb_status_t st = fb_hierarchical_clustering(X, 3, 2, labels, 2);
        ASSERT_EQ_INT(0, st, "fb_hierarchical_clustering should succeed");""",
        """\
        float X[6] = {0,0, 0.1f,0, 5,5};
        float dist_mat[9] = {0};
        fb_status_t st = fb_hierarchical_fit(X, 3, 2, 0, dist_mat);
        ASSERT_EQ_INT(0, st, "fb_hierarchical_fit should succeed");"""
    ),

    # ── fb_kmeans ─────────────────────────────────────────────────
    (
        'fb_status_t st = fb_kmeans(X, 5, 2, 2, 20, centroids, labels);\n'
        '        ASSERT_EQ_INT(0, st, "fb_kmeans should succeed");',
        'fb_status_t st = fb_kmeans_fit(X, 5, 2, 2, 20, centroids, labels);\n'
        '        ASSERT_EQ_INT(0, st, "fb_kmeans_fit should succeed");'
    ),

    # ── fb_dbscan ─────────────────────────────────────────────────
    (
        """\
        /* eps2=0.5 (squared), min_pts=2 */
        fb_status_t st = fb_dbscan(X, 5, 2, 0.5f, 2, labels);
        ASSERT_EQ_INT(0, st, "fb_dbscan should succeed");""",
        """\
        int n_clusters = 0;
        fb_status_t st = fb_dbscan_fit(X, 5, 2, 0.5f, 2, labels, &n_clusters);
        ASSERT_EQ_INT(0, st, "fb_dbscan_fit should succeed");"""
    ),

    # ── fb_linear_regression ─────────────────────────────────────
    (
        """\
        float beta[2] = {0,0};
        fb_status_t st = fb_linear_regression(X, y, 3, 2, beta);
        ASSERT_EQ_INT(0, st, "fb_linear_regression should succeed");""",
        """\
        float coef[2] = {0,0};
        float intercept = 0.0f;
        fb_status_t st = fb_linear_regression_fit(X, y, 3, 2, coef, &intercept);
        ASSERT_EQ_INT(0, st, "fb_linear_regression_fit should succeed");"""
    ),

    # ── fb_ridge_regression ───────────────────────────────────────
    (
        """\
        float beta[2] = {0,0};
        fb_status_t st = fb_ridge_regression(X, y, 3, 2, beta, 0.1f);
        ASSERT_EQ_INT(0, st, "fb_ridge_regression should succeed");""",
        """\
        float coef[2] = {0,0};
        float intercept = 0.0f;
        fb_status_t st = fb_ridge_regression_fit(X, y, 3, 2, 0.1f, coef, &intercept);
        ASSERT_EQ_INT(0, st, "fb_ridge_regression_fit should succeed");"""
    ),

    # ── fb_lasso_regression ───────────────────────────────────────
    (
        """\
        float beta[2] = {0,0};
        fb_status_t st = fb_lasso_regression(X, y, 3, 2, beta, 0.01f, 50);
        ASSERT_EQ_INT(0, st, "fb_lasso_regression should succeed");""",
        """\
        float coef[2] = {0,0};
        float intercept = 0.0f;
        fb_status_t st = fb_lasso_regression_fit(X, y, 3, 2, 0.01f, coef, &intercept);
        ASSERT_EQ_INT(0, st, "fb_lasso_regression_fit should succeed");"""
    ),

    # ── fb_elastic_net_regression ─────────────────────────────────
    (
        """\
        float beta[2] = {0,0};
        fb_status_t st = fb_elastic_net_regression(X, y, 3, 2, beta, 0.01f, 0.01f, 50);
        ASSERT_EQ_INT(0, st, "fb_elastic_net_regression should succeed");""",
        """\
        float coef[2] = {0,0};
        float intercept = 0.0f;
        fb_status_t st = fb_elastic_net_fit(X, y, 3, 2, 0.01f, 0.5f, coef, &intercept);
        ASSERT_EQ_INT(0, st, "fb_elastic_net_fit should succeed");"""
    ),

    # ── fb_logistic_regression ────────────────────────────────────
    (
        """\
        float beta[2] = {0,0};
        fb_status_t st = fb_logistic_regression(X, y, 4, 2, beta, 0.01f, 50);
        ASSERT_EQ_INT(0, st, "fb_logistic_regression should succeed");""",
        """\
        float coef[2] = {0,0};
        float intercept = 0.0f;
        fb_status_t st = fb_logistic_regression_fit(X, y, 4, 2, 50, coef, &intercept);
        ASSERT_EQ_INT(0, st, "fb_logistic_regression_fit should succeed");"""
    ),

    # ── fb_group_norm_forward ─────────────────────────────────────
    (
        """\
        /* batch=1, channels=4, hw=2, groups=2 */
        fb_status_t st = fb_group_norm_forward(input, gamma, beta_v, output, 1, 4, 2, 2, 1e-5f);""",
        """\
        /* N=1, C=4, H=2, W=1, num_groups=2 */
        fb_status_t st = fb_dnn_groupnorm_forward(1, 4, 2, 1, input, 2, gamma, beta_v, 1e-5f, output);"""
    ),

    # ── fb_instance_norm_forward ──────────────────────────────────
    (
        """\
        /* batch=1, channels=4, hw=2 */
        fb_status_t st = fb_instance_norm_forward(input, gamma, beta_v, output, 1, 4, 2, 1e-5f);""",
        """\
        /* N=1, C=4, H=2, W=1 */
        fb_status_t st = fb_dnn_instancenorm_forward(1, 4, 2, 1, input, gamma, beta_v, 1e-5f, output);"""
    ),

    # ── fb_pca_incremental_fit (missing batch_size arg) ───────────
    (
        'fb_status_t st = fb_pca_incremental_fit(data, 3, 2, 2, &model);',
        'fb_status_t st = fb_pca_incremental_fit(data, 3, 2, 2, 3, &model);'
    ),

    # ── fb_pca_kernel_fit (7 args → 6 args, no kernel_type) ──────
    (
        'fb_status_t st = fb_pca_kernel_fit(data, 3, 2, 2, 0, 1.0f, &model);',
        'fb_status_t st = fb_pca_kernel_fit(data, 3, 2, 2, 1.0f, &model);'
    ),
]

applied = 0
not_found = []
for old, new in REPLACEMENTS:
    if old in src:
        src = src.replace(old, new, 1)
        applied += 1
    else:
        not_found.append(old[:60].replace('\n', '\\n'))

with open(TESTFILE, "w", encoding="utf-8") as f:
    f.write(src)

print(f"[+] Applied {applied}/{len(REPLACEMENTS)} replacements")
if not_found:
    print(f"[!] {len(not_found)} replacement(s) NOT found:")
    for s in not_found:
        print(f"    {s!r}")
print("Done.")
