/*
 * test_fb_rng_uniform_basic.c
 */
#include "fb_rng.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_rng_uniform tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_status_t st = fb_rng_create_philox(&rng, 42ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create philox");

    const int N = 1000;
    float *xs = (float *)malloc((size_t)N * sizeof(float));
    st = fb_rng_suniform(rng, N, xs, 0.0f, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "suniform status");

    /* All values should be in [0,1] */
    int in_range = 1;
    for (int i = 0; i < N; ++i)
        if (xs[i] < 0.0f || xs[i] > 1.0f) {
            in_range = 0;
            break;
        }
    ASSERT_TRUE(in_range, "all uniform samples in [0,1]");

    free(xs);

    /* Double uniform in [-5, 5] */
    double *xd = (double *)malloc((size_t)N * sizeof(double));
    st = fb_rng_duniform(rng, N, xd, -5.0, 5.0);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "duniform status");

    int in_range_d = 1;
    for (int i = 0; i < N; ++i)
        if (xd[i] < -5.0 || xd[i] > 5.0) {
            in_range_d = 0;
            break;
        }
    ASSERT_TRUE(in_range_d, "all double uniform samples in [-5,5]");

    free(xd);
    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
