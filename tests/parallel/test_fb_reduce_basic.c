/*
 * test_fb_reduce_basic.c — reduction and prefix-scan primitives
 */
#include "fb_parallel.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_parallel reduce tests ===\n");

    /* Sum 1..10 = 55 */
    float xs[10] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    float s = 0.0f;
    fb_status_t st = fb_reduce_sum_s(10, xs, &s);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_sum_s status");
    ASSERT_EQ_FLT(s, 55.0f, 1e-4f, "reduce_sum_s(1..10)=55");

    /* Max */
    float mx = 0.0f;
    st = fb_reduce_max_s(10, xs, &mx);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_max_s status");
    ASSERT_EQ_FLT(mx, 10.0f, 1e-4f, "reduce_max_s=10");

    /* Min */
    float mn = 0.0f;
    st = fb_reduce_min_s(10, xs, &mn);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_min_s status");
    ASSERT_EQ_FLT(mn, 1.0f, 1e-4f, "reduce_min_s=1");

    /* Double sum */
    double xd[5] = {10.0, 20.0, 30.0, 40.0, 50.0};
    double sd = 0.0;
    st = fb_reduce_sum_d(5, xd, &sd);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_sum_d status");
    ASSERT_EQ_DBL(sd, 150.0, 1e-12, "reduce_sum_d=150");

    /* argmax */
    int amax = -1;
    st = fb_reduce_argmax_s(10, xs, &amax);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_argmax_s status");
    ASSERT_EQ_INT(amax, 9, "argmax(1..10)=9");

    /* norm2 of [3,4] = 5 */
    float xn[2] = {3.0f, 4.0f};
    float n2 = 0.0f;
    st = fb_reduce_norm2_s(2, xn, &n2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_norm2_s status");
    ASSERT_EQ_FLT(n2, 5.0f, 1e-5f, "norm2([3,4])=5");

    /* Inclusive prefix scan: [1,2,3,4] -> [1,3,6,10] */
    float xi[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float yi[4] = {0};
    st = fb_scan_sum_s(4, xi, yi, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "scan_sum_s status");
    ASSERT_EQ_FLT(yi[0], 1.0f, 1e-5f, "scan[0]=1");
    ASSERT_EQ_FLT(yi[1], 3.0f, 1e-5f, "scan[1]=3");
    ASSERT_EQ_FLT(yi[2], 6.0f, 1e-5f, "scan[2]=6");
    ASSERT_EQ_FLT(yi[3], 10.0f, 1e-5f, "scan[3]=10");

    /* Exclusive prefix scan: [1,2,3,4] -> [0,1,3,6] */
    float ye[4] = {0};
    st = fb_scan_sum_s(4, xi, ye, 0);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "scan_sum_s excl status");
    ASSERT_EQ_FLT(ye[0], 0.0f, 1e-5f, "scan_excl[0]=0");
    ASSERT_EQ_FLT(ye[1], 1.0f, 1e-5f, "scan_excl[1]=1");
    ASSERT_EQ_FLT(ye[2], 3.0f, 1e-5f, "scan_excl[2]=3");
    ASSERT_EQ_FLT(ye[3], 6.0f, 1e-5f, "scan_excl[3]=6");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
