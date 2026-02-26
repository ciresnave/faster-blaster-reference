/*
 * test_fb_stats_basic.c — Data Fitting & Statistics (Section 14) and
 *                          Data Analytics & ML Algorithms (Section 15)
 */
#include "fb_stats.h"
#include "test_common.h"
#include "complex_math_builtins.h"

/* Forward declarations — actual symbol names in fb_stats.c
 * (fb_stats.h declares _fit/_predict variants not yet implemented) */
fb_status_t fb_linear_regression(const float *X, const float *y,
                                  int n, int p, float *beta);
fb_status_t fb_kmeans(const float *X, int n, int d, int k, int max_iter,
                       float *centroids, int *labels);

/* -------------------------------------------------------------------------
 * 14.4 Summary statistics
 * ------------------------------------------------------------------------- */

static void test_mean(void) {
    float data[5] = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f };
    float m = 0.0f;
    fb_status_t st = fb_stats_mean(data, 5, &m);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "mean status");
    ASSERT_EQ_FLT(m, 3.0f, 1e-5f, "mean({1..5}) = 3");
}

static void test_variance(void) {
    float data[5] = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f };
    float v = 0.0f;
    fb_status_t st = fb_stats_variance(data, 5, 3.0f, &v);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "variance status");
    /* Sample variance (ddof=1): sum((xi-mean)^2)/(n-1) = 10/4 = 2.5 */
    ASSERT_EQ_FLT(v, 2.5f, 1e-4f, "var({1..5}, mean=3) = 2.5");
}

static void test_std(void) {
    float data[5] = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f };
    float s = 0.0f;
    fb_status_t st = fb_stats_std(data, 5, 3.0f, &s);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "std status");
    /* Sample std = sqrt(2.5) */
    ASSERT_EQ_FLT(s, sqrtf(2.5f), 1e-4f, "std({1..5}) = sqrt(2.5)");
}

static void test_min_max(void) {
    float data[5] = { 3.0f, 1.0f, 4.0f, 1.0f, 5.0f };
    float mn = 0.0f, mx = 0.0f;
    fb_status_t st = fb_stats_min_max(data, 5, &mn, &mx);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "min_max status");
    ASSERT_EQ_FLT(mn, 1.0f, 1e-6f, "min = 1");
    ASSERT_EQ_FLT(mx, 5.0f, 1e-6f, "max = 5");
}

static void test_median_odd(void) {
    /* Unsorted — implementation should sort internally */
    float data[5] = { 3.0f, 1.0f, 4.0f, 1.0f, 5.0f };
    float med = 0.0f;
    fb_status_t st = fb_stats_median(data, 5, &med);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "median(5) status");
    ASSERT_EQ_FLT(med, 3.0f, 1e-5f, "median({1,1,3,4,5}) = 3");
}

static void test_median_even(void) {
    float data[6] = { 3.0f, 1.0f, 4.0f, 1.0f, 5.0f, 9.0f };
    float med = 0.0f;
    fb_status_t st = fb_stats_median(data, 6, &med);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "median(6) status");
    /* sorted: 1,1,3,4,5,9  → (3+4)/2 = 3.5 */
    ASSERT_EQ_FLT(med, 3.5f, 1e-5f, "median({1,1,3,4,5,9}) = 3.5");
}

static void test_covariance(void) {
    /* x=[1,2,3], y=[2,4,6]  →  Sample cov (ddof=1) = sum((xi-x̄)(yi-ȳ))/(n-1) = 4/2 = 2.0 */
    float x[3] = { 1.0f, 2.0f, 3.0f };
    float y[3] = { 2.0f, 4.0f, 6.0f };
    float cov = 0.0f;
    fb_status_t st = fb_stats_covariance(x, y, 3, &cov);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "covariance status");
    /* Population cov(x,y) = E[xy] - E[x]*E[y] = (2+8+18)/3 - 2*4 = 9.333-8 = 1.333 */
    ASSERT_EQ_FLT(cov, 2.0f, 1e-4f, "sample cov(x,y) = 2.0");
}

static void test_zscore(void) {
    float data[4] = { 0.0f, 1.0f, 2.0f, 3.0f };
    float out[4]  = { 0 };
    fb_status_t st = fb_stats_zscore(data, 4, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "zscore status");
    /* Mean of z-scores must be ~0 */
    float sum = out[0] + out[1] + out[2] + out[3];
    ASSERT_EQ_FLT(sum, 0.0f, 1e-4f, "sum(zscores) = 0");
}

static void test_stats_sum(void) {
    float data[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float sum = 0.0f;
    fb_status_t st = fb_stats_sum(data, 4, &sum);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sum status");
    ASSERT_EQ_FLT(sum, 10.0f, 1e-5f, "sum({1,2,3,4}) = 10");
}

static void test_stats_raw_moments(void) {
    float data[3] = { 1.0f, 2.0f, 3.0f };
    float moments[3] = { 0.0f, 0.0f, 0.0f };
    fb_status_t st = fb_stats_raw_moments(data, 3, 3, moments);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "raw moments status");
    ASSERT_EQ_FLT(moments[0], 2.0f, 1e-5f, "raw moment 1 = 2");
    ASSERT_EQ_FLT(moments[1], 14.0f / 3.0f, 1e-5f, "raw moment 2 = 14/3");
    ASSERT_EQ_FLT(moments[2], 12.0f, 1e-5f, "raw moment 3 = 12");
}

static void test_stats_central_moments(void) {
    float data[3] = { 1.0f, 2.0f, 3.0f };
    float moments[3] = { 0.0f, 0.0f, 0.0f };
    fb_status_t st = fb_stats_central_moments(data, 3, 2.0f, 3, moments);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "central moments status");
    ASSERT_EQ_FLT(moments[0], 0.0f, 1e-5f, "central moment 1 = 0");
    ASSERT_EQ_FLT(moments[1], 2.0f / 3.0f, 1e-5f, "central moment 2 = 2/3");
    ASSERT_EQ_FLT(moments[2], 0.0f, 1e-5f, "central moment 3 = 0");
}

static void test_stats_covariance_matrix(void) {
    float data[6] = {
        1.0f, 2.0f,
        2.0f, 4.0f,
        3.0f, 6.0f
    };
    float cov[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
    fb_status_t st = fb_stats_covariance_matrix(data, 3, 2, cov);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "covariance matrix status");
    ASSERT_EQ_FLT(cov[0], 1.0f, 1e-5f, "cov(0,0) = 1");
    ASSERT_EQ_FLT(cov[1], 2.0f, 1e-5f, "cov(0,1) = 2");
    ASSERT_EQ_FLT(cov[2], 2.0f, 1e-5f, "cov(1,0) = 2");
    ASSERT_EQ_FLT(cov[3], 4.0f, 1e-5f, "cov(1,1) = 4");
}

static void test_stats_correlation_matrix(void) {
    float data[6] = {
        1.0f, 2.0f,
        2.0f, 4.0f,
        3.0f, 6.0f
    };
    float corr[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
    fb_status_t st = fb_stats_correlation_matrix(data, 3, 2, corr);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "correlation matrix status");
    ASSERT_EQ_FLT(corr[0], 1.0f, 1e-5f, "corr(0,0) = 1");
    ASSERT_EQ_FLT(corr[1], 1.0f, 1e-5f, "corr(0,1) = 1");
    ASSERT_EQ_FLT(corr[2], 1.0f, 1e-5f, "corr(1,0) = 1");
    ASSERT_EQ_FLT(corr[3], 1.0f, 1e-5f, "corr(1,1) = 1");
}

static void test_stats_modified_zscore(void) {
    float data[4] = { 1.0f, 2.0f, 3.0f, 100.0f };
    float out[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
    fb_status_t st = fb_stats_modified_zscore(data, 4, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "modified zscore status");
    ASSERT_TRUE(out[3] > 50.0f, "largest point has very large modified zscore");
    ASSERT_TRUE(out[0] < 0.0f, "first point below median");
    ASSERT_TRUE(out[2] > 0.0f, "third point above median");
}

static void test_stats_iqr_outliers(void) {
    float data[5] = { 1.0f, 2.0f, 2.0f, 3.0f, 100.0f };
    int flags[5] = { 0, 0, 0, 0, 0 };
    fb_status_t st = fb_stats_iqr_outliers(data, 5, 1.5f, flags);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "iqr outliers status");
    ASSERT_EQ_INT(flags[0], 0, "1 is not outlier");
    ASSERT_EQ_INT(flags[1], 0, "2 is not outlier");
    ASSERT_EQ_INT(flags[2], 0, "2 is not outlier");
    ASSERT_EQ_INT(flags[3], 0, "3 is not outlier");
    ASSERT_EQ_INT(flags[4], 1, "100 is outlier");
}

/* -------------------------------------------------------------------------
 * 14.1-14.2 Splines
 * ------------------------------------------------------------------------- */

static void test_linear_spline(void) {
    float x[3] = { 0.0f, 1.0f, 2.0f };
    float y[3] = { 0.0f, 1.0f, 4.0f };   /* y = x² roughly */
    fb_spline_t *sp = NULL;
    fb_status_t st = fb_spline_create_1d_linear(x, y, 3, &sp);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "linear spline create");
    ASSERT_TRUE(sp != NULL, "spline handle non-NULL");

    /* Evaluate at x=0.5: linear interp between (0,0) and (1,1) → 0.5 */
    float q = 0.5f, result = 0.0f;
    st = fb_spline_eval(sp, &q, &result, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "linear spline eval");
    ASSERT_EQ_FLT(result, 0.5f, 1e-4f, "linear spline at x=0.5 → 0.5");

    /* Evaluate at x=1.5: linear interp between (1,1) and (2,4) → 2.5 */
    q = 1.5f;
    st = fb_spline_eval(sp, &q, &result, 1);
    ASSERT_EQ_FLT(result, 2.5f, 1e-4f, "linear spline at x=1.5 → 2.5");

    fb_spline_destroy(sp);
}

static void test_spline_knot_exact(void) {
    /* Evaluating exactly at a knot should return the knot value */
    float x[4] = { 0.0f, 1.0f, 2.0f, 3.0f };
    float y[4] = { 1.0f, 3.0f, 2.0f, 5.0f };
    fb_spline_t *sp = NULL;
    fb_status_t st = fb_spline_create_1d_linear(x, y, 4, &sp);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "spline create 4pts");

    float q = 2.0f, result = 0.0f;
    st = fb_spline_eval(sp, &q, &result, 1);
    ASSERT_EQ_FLT(result, 2.0f, 1e-4f, "spline eval at knot x=2 → 2");
    fb_spline_destroy(sp);
}

/* -------------------------------------------------------------------------
 * 15.5 Preprocessing
 * ------------------------------------------------------------------------- */

static void test_standardize(void) {
    float data[5] = { 2.0f, 4.0f, 4.0f, 4.0f, 6.0f };
    float out[5]  = { 0 };
    fb_status_t st = fb_standardize(data, 5, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "standardize status");
    /* Mean=4, std=sqrt(4)=2; standardized mean should be ~0 */
    float sum = out[0]+out[1]+out[2]+out[3]+out[4];
    ASSERT_EQ_FLT(sum, 0.0f, 1e-4f, "standardize: sum = 0");
}

static void test_min_max_scale(void) {
    float data[4] = { 0.0f, 1.0f, 2.0f, 4.0f };
    float out[4]  = { 0 };
    fb_status_t st = fb_min_max_scale(data, 4, 0.0f, 1.0f, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "min_max_scale status");
    ASSERT_EQ_FLT(out[0], 0.0f, 1e-5f, "scale min → 0");
    ASSERT_EQ_FLT(out[3], 1.0f, 1e-5f, "scale max → 1");
    ASSERT_EQ_FLT(out[2], 0.5f, 1e-5f, "scale 2/4 → 0.5");
}

/* -------------------------------------------------------------------------
 * 15.2 Linear models
 * ------------------------------------------------------------------------- */

static void test_linear_regression(void) {
    /* y = 2x + 1, three samples.
     * Augment X with intercept column: X_aug = [[1,1],[2,1],[3,1]] (n=3, p=2)
     * fb_linear_regression solves least squares for beta = [slope, intercept] */
    float X[6]    = { 1.0f, 1.0f,   /* row 0: [x, 1] */
                      2.0f, 1.0f,   /* row 1 */
                      3.0f, 1.0f }; /* row 2 */
    float y[3]    = { 3.0f, 5.0f, 7.0f };
    float beta[2] = { 0.0f, 0.0f };
    fb_status_t st = fb_linear_regression(X, y, 3, 2, beta);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "linreg status");
    ASSERT_EQ_FLT(beta[0], 2.0f, 1e-3f, "linreg slope ≈ 2");
    ASSERT_EQ_FLT(beta[1], 1.0f, 1e-3f, "linreg intercept ≈ 1");

    /* Manual prediction: y = beta[0]*x + beta[1] */
    float pred4 = beta[0] * 4.0f + beta[1];
    float pred5 = beta[0] * 5.0f + beta[1];
    ASSERT_EQ_FLT(pred4,  9.0f, 1e-3f, "predict(4) = 9");
    ASSERT_EQ_FLT(pred5, 11.0f, 1e-3f, "predict(5) = 11");
}

/* -------------------------------------------------------------------------
 * 15.3 k-Means (smoke test: 1-D, 2 clusters)
 * ------------------------------------------------------------------------- */

static void test_kmeans(void) {
    /* Two obvious clusters: {1, 1.1, 1.2} and {9, 9.1, 9.2} */
    float data[6]       = { 1.0f, 1.1f, 1.2f, 9.0f, 9.1f, 9.2f };
    float centroids[2]  = { 0 };
    int   labels[6]     = { -1, -1, -1, -1, -1, -1 };
    /* fb_kmeans(X, n, d, k, max_iter, centroids, labels) */
    fb_status_t st = fb_kmeans(data, 6, 1, 2, 100, centroids, labels);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "kmeans fit status");
    /* First three and last three must share labels */
    ASSERT_EQ_INT(labels[0], labels[1], "kmeans: sample 0 and 1 same cluster");
    ASSERT_EQ_INT(labels[1], labels[2], "kmeans: sample 1 and 2 same cluster");
    ASSERT_EQ_INT(labels[3], labels[4], "kmeans: sample 3 and 4 same cluster");
    ASSERT_EQ_INT(labels[4], labels[5], "kmeans: sample 4 and 5 same cluster");
    /* The two group labels must differ */
    ASSERT_TRUE(labels[0] != labels[3], "kmeans: different clusters");
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_stats tests (Sections 14 & 15) ===\n");

    test_mean();
    test_variance();
    test_std();
    test_min_max();
    test_median_odd();
    test_median_even();
    test_covariance();
    test_zscore();
    test_stats_sum();
    test_stats_raw_moments();
    test_stats_central_moments();
    test_stats_covariance_matrix();
    test_stats_correlation_matrix();
    test_stats_modified_zscore();
    test_stats_iqr_outliers();
    test_linear_spline();
    test_spline_knot_exact();
    test_standardize();
    test_min_max_scale();
    test_linear_regression();
    test_kmeans();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
