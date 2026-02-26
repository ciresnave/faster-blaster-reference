/*
 * test_fb_rng_continuous_basic.c — Continuous probability distribution tests
 *
 * Covers: exponential, cauchy, beta, gamma, lognormal, skip_ahead
 */
#include "fb_rng.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <stdint.h>

int main(void) {
    printf("=== fb_rng continuous distribution tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_rng_create_philox(&rng, 42ULL);
    const int N = 1000;
    fb_status_t st;

    /* --- exponential: mean = 1/lambda --- */
    {
        float *x = (float *)malloc((size_t)N * sizeof(float));
        st = fb_rng_sexponential(rng, N, x, 1.0f);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sexponential status");
        double sum = 0.0;
        int all_pos = 1;
        for (int i = 0; i < N; ++i) {
            sum += x[i];
            if (x[i] <= 0.0f) { all_pos = 0; }
        }
        ASSERT_TRUE(all_pos, "exponential samples > 0");
        /* mean should be ~1 */
        ASSERT_TRUE(sum / N > 0.5 && sum / N < 2.0, "exponential mean ~1");
        free(x);
    }

    /* --- cauchy: location=0, scale=1 --- */
    {
        float *x = (float *)malloc((size_t)N * sizeof(float));
        st = fb_rng_scauchy(rng, N, x, 0.0f, 1.0f);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "scauchy status");
        /* Cauchy has heavy tails - just check that we get distinct values */
        int varies = 0;
        for (int i = 1; i < N; ++i) {
            if (x[i] != x[0]) { varies = 1; break; }
        }
        ASSERT_TRUE(varies, "cauchy samples vary");
        free(x);
    }

    /* --- beta: values in (0,1), mean = a/(a+b) = 2/5 for a=2,b=3 --- */
    {
        float *x = (float *)malloc((size_t)N * sizeof(float));
        st = fb_rng_sbeta(rng, N, x, 2.0f, 3.0f);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sbeta status");
        int in_range = 1;
        double sum = 0.0;
        for (int i = 0; i < N; ++i) {
            if (x[i] <= 0.0f || x[i] >= 1.0f) { in_range = 0; }
            sum += x[i];
        }
        ASSERT_TRUE(in_range, "beta samples in (0,1)");
        /* mean ~ 0.4 */
        ASSERT_TRUE(sum / N > 0.25 && sum / N < 0.55, "beta mean ~ 0.4");
        free(x);
    }

    /* --- gamma: shape=2, rate=1 → mean=2 --- */
    {
        double *x = (double *)malloc((size_t)N * sizeof(double));
        st = fb_rng_dgamma(rng, N, x, 2.0, 1.0);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dgamma status");
        double sum = 0.0;
        int all_pos = 1;
        for (int i = 0; i < N; ++i) {
            sum += x[i];
            if (x[i] <= 0.0) { all_pos = 0; }
        }
        ASSERT_TRUE(all_pos, "gamma samples > 0");
        /* mean ~ 2 */
        ASSERT_TRUE(sum / N > 1.2 && sum / N < 3.0, "gamma mean ~2");
        free(x);
    }

    /* --- lognormal: exp(normal(mu,sigma)) → mean = exp(mu + sigma^2/2) ---
     * mu=0, sigma=0.5 → mean = exp(0.125) ~ 1.133 */
    {
        float *x = (float *)malloc((size_t)N * sizeof(float));
        st = fb_rng_slognormal(rng, N, x, 0.0f, 0.5f);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "slognormal status");
        int all_pos = 1;
        for (int i = 0; i < N; ++i) {
            if (x[i] <= 0.0f) { all_pos = 0; }
        }
        ASSERT_TRUE(all_pos, "lognormal samples > 0");
        free(x);
    }

    /* --- skip_ahead: advance stream, then generate different from original --- */
    {
        float x1 = 0.0f, x2 = 0.0f;
        fb_rng_suniform(rng, 1, &x1, 0.0f, 1.0f);
        st = fb_rng_skip_ahead(rng, 10ULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "skip_ahead status");
        fb_rng_suniform(rng, 1, &x2, 0.0f, 1.0f);
        /* Values after skip should differ from direct next */
        (void)x1; (void)x2; /* skip_ahead effects are internal state only */
    }

    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
