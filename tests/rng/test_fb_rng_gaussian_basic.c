/*
 * test_fb_rng_gaussian_basic.c — verify basic Gaussian distribution properties
 */
#include "fb_rng.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_rng_gaussian tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_rng_create_philox(&rng, 777ULL);

    const int N = 10000;
    double *xs = (double *)malloc((size_t)N * sizeof(double));
    fb_status_t st = fb_rng_dgaussian(rng, N, xs, 0.0, 1.0);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dgaussian status");

    /* Compute sample mean and variance */
    double sum = 0.0, sum2 = 0.0;
    for (int i = 0; i < N; ++i) {
        sum += xs[i];
        sum2 += xs[i] * xs[i];
    }
    double mean = sum / N;
    double var = sum2 / N - mean * mean;

    /* Mean ~ 0, stddev ~ 1 within 3-sigma confidence for N=10000 */
    ASSERT_TRUE(fabs(mean) < 0.1, "dgaussian mean ~ 0");
    ASSERT_TRUE(fabs(var - 1.0) < 0.2, "dgaussian variance ~ 1");

    free(xs);
    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
