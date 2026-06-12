#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_gather_d_collects_requested_double_elements(void) {
    TEST_SUITE("fb_gather_d basic");
    TEST_CASE("fb_gather_d collects requested double elements");

    const double src[4] = {1.5, 2.5, 3.5, 4.5};
    const int idx[3] = {3, 1, 0};
    double dst[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_gather_d(3, src, idx, dst), (int)FB_STATUS_SUCCESS, "fb_gather_d status");
    ASSERT_EQ_FLT((float)dst[0], 4.5f, 1e-5f, "gather_d dst[0]");
    ASSERT_EQ_FLT((float)dst[1], 2.5f, 1e-5f, "gather_d dst[1]");
    ASSERT_EQ_FLT((float)dst[2], 1.5f, 1e-5f, "gather_d dst[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_gather_d_collects_requested_double_elements();
    print_test_summary("fb_gather_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}