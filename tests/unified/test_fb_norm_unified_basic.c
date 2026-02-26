/*
 * test_fb_norm_unified_basic.c — layer norm on [1,2,3,4]
 */
#include "fb_unified.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_norm_unified tests ===\n");

    /* Layer norm on [1,2,3,4] (1 row, 4 cols)
     * mean=2.5, var=1.25, std=sqrt(1.25)
     * normalised: (x-2.5)/sqrt(1.25+1e-6)
     */
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {0.0f};
    float eps = 1e-6f;

    fb_status_t st = fb_norm_unified(FB_NORM_LAYER, FB_PREC_FP32, x, y, 1, 4, 1, eps, NULL, NULL, NULL, NULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "layer_norm status");

    /* Expected values */
    float mean = 2.5f;
    float std_val = sqrtf(1.25f + eps);
    float e0 = (1.0f - mean) / std_val;
    float e1 = (2.0f - mean) / std_val;
    float e2 = (3.0f - mean) / std_val;
    float e3 = (4.0f - mean) / std_val;

    ASSERT_EQ_FLT(y[0], e0, 1e-5f, "norm[0]");
    ASSERT_EQ_FLT(y[1], e1, 1e-5f, "norm[1]");
    ASSERT_EQ_FLT(y[2], e2, 1e-5f, "norm[2]");
    ASSERT_EQ_FLT(y[3], e3, 1e-5f, "norm[3]");

    /* Z-score with 2 rows x 2 cols */
    float x2[4] = {0.0f, 2.0f, 1.0f, 3.0f};
    float y2[4];
    st = fb_norm_unified(FB_NORM_ZSCORE, FB_PREC_FP32, x2, y2, 2, 2, 1, eps, NULL, NULL, NULL, NULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "zscore status");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
