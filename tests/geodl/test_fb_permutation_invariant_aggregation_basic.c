#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_permutation_invariant_aggregation_sums_features(void) {
    TEST_CASE("fb_permutation_invariant_aggregation sums features across atoms");

    const float features[6] = {
        1.0f, 2.0f,
        3.0f, 4.0f,
        5.0f, 6.0f
    };
    const float expected[2] = {9.0f, 12.0f};
    float aggregated[2] = {0.0f, 0.0f};

    fb_status_t status = fb_permutation_invariant_aggregation(features, 3, 2, aggregated);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_permutation_invariant_aggregation status");
    assert_float_array_close(aggregated, expected, 2, 1e-6f, "fb_permutation_invariant_aggregation output");
}

static void test_fb_permutation_invariant_aggregation_invalid_args(void) {
    TEST_CASE("fb_permutation_invariant_aggregation rejects invalid arguments");

    const float features[2] = {1.0f, 2.0f};
    float aggregated[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_permutation_invariant_aggregation(features, 1, 0, aggregated), (int)FB_STATUS_INVALID_ARG, "fb_permutation_invariant_aggregation rejects non-positive feature dimension");
}

int main(void) {
    TEST_SUITE("fb_permutation_invariant_aggregation basic");
    reset_test_stats();

    test_fb_permutation_invariant_aggregation_sums_features();
    test_fb_permutation_invariant_aggregation_invalid_args();

    print_test_summary("fb_permutation_invariant_aggregation basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}