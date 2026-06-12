#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scatter_add_d_accumulates_duplicate_indices_deterministically(void) {
    TEST_SUITE("fb_scatter_add_d basic");
    TEST_CASE("fb_scatter_add_d accumulates duplicate indices deterministically");

    const double src[3] = {9007199254740992.0, 1.0, -9007199254740992.0};
    const int idx[3] = {0, 0, 0};
    double dst[2] = {0.0, 3.0};

    ASSERT_EQ_INT((int)fb_scatter_add_d(3, src, idx, dst, 2), (int)FB_STATUS_SUCCESS,
                  "fb_scatter_add_d status");
    ASSERT_EQ_DBL(dst[0], 0.0, 0.0, "fb_scatter_add_d applies duplicate updates in input order");
    ASSERT_EQ_DBL(dst[1], 3.0, 0.0, "fb_scatter_add_d leaves dst[1] unchanged");
}

static void test_fb_scatter_add_d_rejects_out_of_range_indices_after_prior_updates(void) {
    TEST_CASE("fb_scatter_add_d rejects out-of-range indices after prior updates");

    const double src[3] = {0.5, 1.25, -2.0};
    const int idx[3] = {0, 2, 1};
    double dst[2] = {10.0, -4.0};

    ASSERT_EQ_INT((int)fb_scatter_add_d(3, src, idx, dst, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_add_d rejects out-of-range indices");
    ASSERT_EQ_DBL(dst[0], 10.5, 0.0, "fb_scatter_add_d preserves prior valid accumulation");
    ASSERT_EQ_DBL(dst[1], -4.0, 0.0, "fb_scatter_add_d stops before later writes");
}

int main(void) {
    reset_test_stats();
    test_fb_scatter_add_d_accumulates_duplicate_indices_deterministically();
    test_fb_scatter_add_d_rejects_out_of_range_indices_after_prior_updates();
    print_test_summary("fb_scatter_add_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}