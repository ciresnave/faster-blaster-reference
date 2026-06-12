#include "fb_stats.h"
#include "test_common.h"

static void test_fb_elastic_net_regression_rejects_invalid_args(void) {
    TEST_SUITE("fb_elastic_net_regression basic");
    TEST_CASE("fb_elastic_net_regression rejects invalid arguments");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {2.0f, -3.0f};
    float beta[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_elastic_net_regression(NULL, y, 2, 2, beta, 0.25f, 0.5f, 50), (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_regression rejects null X");
    ASSERT_EQ_INT((int)fb_elastic_net_regression(X, NULL, 2, 2, beta, 0.25f, 0.5f, 50), (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_regression rejects null y");
    ASSERT_EQ_INT((int)fb_elastic_net_regression(X, y, 2, 2, NULL, 0.25f, 0.5f, 50), (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_regression rejects null beta");
    ASSERT_EQ_INT((int)fb_elastic_net_regression(X, y, 0, 2, beta, 0.25f, 0.5f, 50), (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_regression rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_elastic_net_regression(X, y, 2, 0, beta, 0.25f, 0.5f, 50), (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_regression rejects nonpositive feature count");
}

static void test_fb_elastic_net_regression_mixes_l1_and_l2_shrinkage(void) {
    TEST_CASE("fb_elastic_net_regression mixes l1 and l2 shrinkage");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {2.0f, -3.0f};
    float beta[2] = {0.0f, 0.0f};
    fb_status_t status = fb_elastic_net_regression(X, y, 2, 2, beta, 0.25f, 0.5f, 50);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elastic_net_regression status");
    ASSERT_EQ_FLT(beta[0], 0.75f, 1e-5f, "elastic net beta0");
    ASSERT_EQ_FLT(beta[1], -1.25f, 1e-5f, "elastic net beta1");
}

int main(void) {
    reset_test_stats();
    test_fb_elastic_net_regression_rejects_invalid_args();
    test_fb_elastic_net_regression_mixes_l1_and_l2_shrinkage();
    print_test_summary("fb_elastic_net_regression basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}