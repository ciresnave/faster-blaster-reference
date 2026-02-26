/*
 * test_fb_rng_discrete_basic.c — smoke tests for Poisson, Binomial, Bernoulli
 */
#include "fb_rng.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_rng_discrete tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_rng_create_mt19937(&rng, 123ULL);

    int N = 1000;
    double *xp = (double *)malloc((size_t)N * sizeof(double));

    /* Poisson(5): mean should be ~5 */
    fb_status_t st = fb_rng_dpoisson(rng, N, xp, 5.0);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dpoisson status");
    double sum = 0.0;
    for (int i = 0; i < N; ++i)
        sum += xp[i];
    ASSERT_TRUE(fabs(sum / N - 5.0) < 1.0, "Poisson(5) mean in [4,6]");

    /* Binomial(10, 0.5): mean ~ 5 */
    st = fb_rng_dbinomial(rng, N, xp, 10, 0.5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dbinomial status");
    sum = 0.0;
    for (int i = 0; i < N; ++i)
        sum += xp[i];
    ASSERT_TRUE(fabs(sum / N - 5.0) < 1.0, "Binomial(10,0.5) mean ~ 5");

    /* Bernoulli(0.5): about half should be 1 */
    st = fb_rng_dbernoulli(rng, N, xp, 0.5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dbernoulli status");
    sum = 0.0;
    for (int i = 0; i < N; ++i)
        sum += xp[i];
    ASSERT_TRUE(fabs(sum / N - 0.5) < 0.1, "Bernoulli(0.5) ~half ones");

    free(xp);
    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
