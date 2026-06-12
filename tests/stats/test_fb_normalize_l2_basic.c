#include "test_common.h"

extern fb_status_t fb_normalize_l2(const float *X, float *X_out, int n, int p);

static void assert_float_array_close_local(const float *actual, const float *expected,
                                           int n, float tol, const char *label) {
    for (int i = 0; i < n; ++i) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, message);
    }
}

static void test_fb_normalize_l2_normalizes_each_row(void) {
    TEST_CASE("fb_normalize_l2 normalizes rows and preserves zero rows");

    const float X[9] = {
        3.0f, 4.0f, 0.0f,
        0.0f, 0.0f, 0.0f,
        1.0f, 2.0f, 2.0f,
    };
    const float expected[9] = {
        0.6f, 0.8f, 0.0f,
        0.0f, 0.0f, 0.0f,
        1.0f / 3.0f, 2.0f / 3.0f, 2.0f / 3.0f,
    };
    float X_out[9] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_normalize_l2(X, X_out, 3, 3), (int)FB_STATUS_SUCCESS,
                  "fb_normalize_l2 status");
    assert_float_array_close_local(X_out, expected, 9, 1e-6f, "fb_normalize_l2 output");
}

static void test_fb_normalize_l2_rejects_invalid_arguments(void) {
    TEST_CASE("fb_normalize_l2 rejects invalid arguments");

    const float X[3] = {1.0f, 2.0f, 3.0f};
    float X_out[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_normalize_l2(NULL, X_out, 1, 3), (int)FB_STATUS_INVALID_ARG,
                  "fb_normalize_l2 rejects NULL input");
    ASSERT_EQ_INT((int)fb_normalize_l2(X, NULL, 1, 3), (int)FB_STATUS_INVALID_ARG,
                  "fb_normalize_l2 rejects NULL output");
    ASSERT_EQ_INT((int)fb_normalize_l2(X, X_out, 0, 3), (int)FB_STATUS_INVALID_ARG,
                  "fb_normalize_l2 rejects non-positive row count");
    ASSERT_EQ_INT((int)fb_normalize_l2(X, X_out, 1, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_normalize_l2 rejects non-positive column count");
}

int main(void) {
    TEST_SUITE("fb_normalize_l2 basic");
    reset_test_stats();

    test_fb_normalize_l2_normalizes_each_row();
    test_fb_normalize_l2_rejects_invalid_arguments();

    print_test_summary("fb_normalize_l2 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}