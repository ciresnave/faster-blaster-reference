/*
 * test_fb_stats_missing_ml_basic.c - Low-level ML coverage for currently
 * uncovered fb_* regression and clustering operations.
 */

#include "fb_stats.h"
#include "test_common.h"

extern fb_status_t fb_ridge_regression(const float *X, const float *y, int n, int p, float *beta, float lambda);
extern fb_status_t fb_lasso_regression(const float *X, const float *y, int n, int p, float *beta, float lambda,
                                       int max_iter);
extern fb_status_t fb_elastic_net_regression(const float *X, const float *y, int n, int p, float *beta, float lambda1,
                                             float lambda2, int max_iter);
extern fb_status_t fb_logistic_regression(const float *X, const float *y, int n, int p, float *beta, float lambda,
                                          int max_iter);
extern fb_status_t fb_dbscan(const float *X, int n, int d, float eps2, int min_pts, int *labels);
extern fb_status_t fb_hierarchical_clustering(const float *X, int n, int d, int *labels, int n_clusters);
extern fb_status_t fb_agglomerative_clustering(const float *X, int n, int d, int *labels, int n_clusters);

static float sigmoidf_scalar(float x) {
    return 1.0f / (1.0f + expf(-x));
}

static void test_fb_ridge_regression_basic(void) {
    TEST_CASE("fb_ridge_regression solves regularized normal equations");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {1.0f, 2.0f};
    float beta[2] = {0.0f, 0.0f};

    fb_status_t status = fb_ridge_regression(X, y, 2, 2, beta, 1.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_ridge_regression status");
    ASSERT_EQ_FLT(beta[0], 0.5f, 1e-6f, "ridge beta0");
    ASSERT_EQ_FLT(beta[1], 1.0f, 1e-6f, "ridge beta1");
}

static void test_fb_lasso_regression_basic(void) {
    TEST_CASE("fb_lasso_regression performs soft-thresholding on identity design");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {2.0f, -3.0f};
    float beta[2] = {0.0f, 0.0f};

    fb_status_t status = fb_lasso_regression(X, y, 2, 2, beta, 0.25f, 50);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_lasso_regression status");
    ASSERT_EQ_FLT(beta[0], 1.5f, 1e-5f, "lasso beta0");
    ASSERT_EQ_FLT(beta[1], -2.5f, 1e-5f, "lasso beta1");
}

static void test_fb_elastic_net_regression_basic(void) {
    TEST_CASE("fb_elastic_net_regression mixes l1 and l2 shrinkage");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {2.0f, -3.0f};
    float beta[2] = {0.0f, 0.0f};

    fb_status_t status = fb_elastic_net_regression(X, y, 2, 2, beta, 0.25f, 0.5f, 50);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elastic_net_regression status");
    ASSERT_EQ_FLT(beta[0], 0.75f, 1e-5f, "elastic net beta0");
    ASSERT_EQ_FLT(beta[1], -1.25f, 1e-5f, "elastic net beta1");
}

static void test_fb_logistic_regression_basic(void) {
    TEST_CASE("fb_logistic_regression learns a positive separating weight");

    const float X[4] = {-2.0f, -1.0f, 1.0f, 2.0f};
    const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    float beta[1] = {0.0f};

    fb_status_t status = fb_logistic_regression(X, y, 4, 1, beta, 0.0f, 3000);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_logistic_regression status");
    ASSERT_TRUE(beta[0] > 0.5f, "logistic beta is positive");
    ASSERT_TRUE(sigmoidf_scalar(beta[0] * X[0]) < 0.5f, "negative sample probability below 0.5");
    ASSERT_TRUE(sigmoidf_scalar(beta[0] * X[3]) > 0.5f, "positive sample probability above 0.5");
}

static void test_fb_dbscan_basic(void) {
    TEST_CASE("fb_dbscan finds two dense clusters");

    const float X[4] = {0.0f, 0.1f, 5.0f, 5.1f};
    int labels[4] = {0, 0, 0, 0};

    fb_status_t status = fb_dbscan(X, 4, 1, 0.04f, 2, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dbscan status");
    ASSERT_TRUE(labels[0] >= 0, "dbscan first cluster assigned");
    ASSERT_TRUE(labels[2] >= 0, "dbscan second cluster assigned");
    ASSERT_EQ_INT(labels[0], labels[1], "dbscan first pair shares label");
    ASSERT_EQ_INT(labels[2], labels[3], "dbscan second pair shares label");
    ASSERT_TRUE(labels[0] != labels[2], "dbscan clusters differ");
}

static void test_fb_hierarchical_clustering_basic(void) {
    TEST_CASE("fb_hierarchical_clustering merges the closest pairs");

    const float X[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    int labels[4] = {-1, -1, -1, -1};

    fb_status_t status = fb_hierarchical_clustering(X, 4, 1, labels, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_hierarchical_clustering status");
    ASSERT_EQ_INT(labels[0], labels[1], "hierarchical first pair shares label");
    ASSERT_EQ_INT(labels[2], labels[3], "hierarchical second pair shares label");
    ASSERT_TRUE(labels[0] != labels[2], "hierarchical clusters differ");
}

static void test_fb_agglomerative_clustering_basic(void) {
    TEST_CASE("fb_agglomerative_clustering matches hierarchical behavior");

    const float X[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    int labels[4] = {-1, -1, -1, -1};

    fb_status_t status = fb_agglomerative_clustering(X, 4, 1, labels, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_agglomerative_clustering status");
    ASSERT_EQ_INT(labels[0], labels[1], "agglomerative first pair shares label");
    ASSERT_EQ_INT(labels[2], labels[3], "agglomerative second pair shares label");
    ASSERT_TRUE(labels[0] != labels[2], "agglomerative clusters differ");
}

int main(void) {
    TEST_SUITE("Missing Stats/ML Tests");
    reset_test_stats();

    test_fb_ridge_regression_basic();
    test_fb_lasso_regression_basic();
    test_fb_elastic_net_regression_basic();
    test_fb_logistic_regression_basic();
    test_fb_dbscan_basic();
    test_fb_hierarchical_clustering_basic();
    test_fb_agglomerative_clustering_basic();

    print_test_summary("Missing Stats/ML Tests");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}