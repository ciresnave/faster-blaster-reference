#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scatter_add_s_accumulates_duplicate_indices_deterministically(void) {
    TEST_SUITE("fb_scatter_add_s basic");
    TEST_CASE("fb_scatter_add_s accumulates duplicate indices deterministically");

    const float src[3] = {16777216.0f, 1.0f, -16777216.0f};
    const int idx[3] = {1, 1, 1};
    float dst[3] = {5.0f, 0.0f, -2.0f};

    ASSERT_EQ_INT((int)fb_scatter_add_s(3, src, idx, dst, 3), (int)FB_STATUS_SUCCESS,
                  "fb_scatter_add_s status");
    ASSERT_EQ_FLT(dst[0], 5.0f, 0.0f, "fb_scatter_add_s leaves dst[0] unchanged");
    ASSERT_EQ_FLT(dst[1], 0.0f, 0.0f, "fb_scatter_add_s applies duplicate updates in input order");
    ASSERT_EQ_FLT(dst[2], -2.0f, 0.0f, "fb_scatter_add_s leaves dst[2] unchanged");
}

static void test_fb_scatter_add_s_rejects_negative_indices_after_prior_updates(void) {
    TEST_CASE("fb_scatter_add_s rejects negative indices after prior updates");

    const float src[3] = {2.0f, 3.0f, 4.0f};
    const int idx[3] = {1, -1, 0};
    float dst[2] = {10.0f, 20.0f};

    ASSERT_EQ_INT((int)fb_scatter_add_s(3, src, idx, dst, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_add_s rejects negative indices");
    ASSERT_EQ_FLT(dst[0], 10.0f, 0.0f, "fb_scatter_add_s stops before later writes");
    ASSERT_EQ_FLT(dst[1], 22.0f, 0.0f, "fb_scatter_add_s preserves prior valid accumulation");
}

int main(void) {
    reset_test_stats();
    test_fb_scatter_add_s_accumulates_duplicate_indices_deterministically();
    test_fb_scatter_add_s_rejects_negative_indices_after_prior_updates();
    print_test_summary("fb_scatter_add_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}