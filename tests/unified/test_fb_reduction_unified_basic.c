/*
 * test_fb_reduction_unified_basic.c — sum reduction = n*(n+1)/2
 */
#include "fb_unified.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_reduction_unified tests ===\n");

    /* Sum of 1..10 = 55 */
    int N = 10;
    float xs[10] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    float result = 0.0f;

    fb_status_t st = fb_reduction_unified(FB_REDUCE_SUM, FB_PREC_FP32, xs, (size_t)N, &result, -1, 1, (size_t)N);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_sum status");
    ASSERT_EQ_FLT(result, 55.0f, 1e-4f, "sum(1..10)=55");

    /* Max of [3,1,4,1,5,9,2,6] = 9 */
    float xm[8] = {3, 1, 4, 1, 5, 9, 2, 6};
    float res_max = 0.0f;
    st = fb_reduction_unified(FB_REDUCE_MAX, FB_PREC_FP32, xm, 8, &res_max, -1, 1, 8);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_max status");
    ASSERT_EQ_FLT(res_max, 9.0f, 1e-4f, "max=9");

    /* Double sum */
    double xd[5] = {10, 20, 30, 40, 50};
    double r_d = 0.0;
    st = fb_reduction_unified(FB_REDUCE_SUM, FB_PREC_FP64, xd, 5, &r_d, -1, 1, 5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "double reduce_sum status");
    ASSERT_EQ_DBL(r_d, 150.0, 1e-12, "dbl sum=150");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
