/*
 * test_fb_rng_generic_ops_basic.c — generic fb_rng_* alias API coverage
 */
#include "fb_rng.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <stdlib.h>

static void test_rng_uniform(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_uniform(rng, n, x, 0.0f, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_uniform status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] >= 0.0f && x[i] <= 1.0f, "uniform sample in [0,1]");
    }
    free(x);
}

static void test_rng_gaussian(fb_rng_state_t *rng) {
    const int n = 512;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_gaussian(rng, n, x, 0.0f, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_gaussian status");
    float sum = 0.0f;
    for (int i = 0; i < n; ++i) {
        sum += x[i];
    }
    ASSERT_TRUE(!isnan(sum), "gaussian sum is finite");
    free(x);
}

static void test_rng_lognormal(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_lognormal(rng, n, x, 0.0f, 0.5f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_lognormal status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] > 0.0f, "lognormal sample > 0");
    }
    free(x);
}

static void test_rng_exponential(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_exponential(rng, n, x, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_exponential status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] > 0.0f, "exponential sample > 0");
    }
    free(x);
}

static void test_rng_cauchy(fb_rng_state_t *rng) {
    const int n = 128;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_cauchy(rng, n, x, 0.0f, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_cauchy status");
    int varies = 0;
    for (int i = 1; i < n; ++i) {
        if (x[i] != x[0]) {
            varies = 1;
            break;
        }
    }
    ASSERT_TRUE(varies, "cauchy samples vary");
    free(x);
}

static void test_rng_beta(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_beta(rng, n, x, 2.0f, 3.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_beta status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] > 0.0f && x[i] < 1.0f, "beta sample in (0,1)");
    }
    free(x);
}

static void test_rng_gamma(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_gamma(rng, n, x, 2.0f, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_gamma status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] > 0.0f, "gamma sample > 0");
    }
    free(x);
}

static void test_rng_poisson(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_poisson(rng, n, x, 4.0);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_poisson status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] >= 0.0f, "poisson sample nonnegative");
        ASSERT_TRUE(fabsf(x[i] - roundf(x[i])) < 1e-4f, "poisson sample integer-like");
    }
    free(x);
}

static void test_rng_binomial(fb_rng_state_t *rng) {
    const int n = 256;
    const int n_trials = 12;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_binomial(rng, n, x, n_trials, 0.5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_binomial status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] >= 0.0f && x[i] <= (float)n_trials, "binomial sample in [0,n_trials]");
        ASSERT_TRUE(fabsf(x[i] - roundf(x[i])) < 1e-4f, "binomial sample integer-like");
    }
    free(x);
}

static void test_rng_bernoulli(fb_rng_state_t *rng) {
    const int n = 256;
    float *x = (float *)malloc((size_t)n * sizeof(float));
    fb_status_t st = fb_rng_bernoulli(rng, n, x, 0.25);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_bernoulli status");
    for (int i = 0; i < n; ++i) {
        ASSERT_TRUE(x[i] == 0.0f || x[i] == 1.0f, "bernoulli sample is 0 or 1");
    }
    free(x);
}

int main(void) {
    printf("=== fb_rng generic ops tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_status_t st = fb_rng_create_philox(&rng, 123456ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create philox");

    test_rng_uniform(rng);
    test_rng_gaussian(rng);
    test_rng_lognormal(rng);
    test_rng_exponential(rng);
    test_rng_cauchy(rng);
    test_rng_beta(rng);
    test_rng_gamma(rng);
    test_rng_poisson(rng);
    test_rng_binomial(rng);
    test_rng_bernoulli(rng);

    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
