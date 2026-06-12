#include "fb_rng.h"
#include "test_common.h"
#include <math.h>

static void test_fb_rng_binomial_deterministic_bounded_samples(void) {
    TEST_CASE("fb_rng_binomial produces deterministic bounded samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    const int n_trials = 10;

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 202ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_binomial first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 202ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_binomial second create status");

    ASSERT_EQ_INT((int)fb_rng_binomial(rng_a, 6, out_a, n_trials, 0.5), (int)FB_STATUS_SUCCESS,
                  "fb_rng_binomial first status");
    ASSERT_EQ_INT((int)fb_rng_binomial(rng_b, 6, out_b, n_trials, 0.5), (int)FB_STATUS_SUCCESS,
                  "fb_rng_binomial second status");

    for (int i = 0; i < 6; ++i) {
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_binomial same-seed sample matches");
        ASSERT_TRUE(out_a[i] >= 0.0F && out_a[i] <= (float)n_trials,
                    "fb_rng_binomial sample stays within trial bounds");
        ASSERT_TRUE(fabsf(out_a[i] - roundf(out_a[i])) < 1e-4F, "fb_rng_binomial sample is integer-like");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_binomial_invalid_args(void) {
    TEST_CASE("fb_rng_binomial rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 6ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_binomial invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_binomial(NULL, 1, out, 4, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_binomial null-state status");
    ASSERT_EQ_INT((int)fb_rng_binomial(rng, 1, NULL, 4, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_binomial null-output status");
    ASSERT_EQ_INT((int)fb_rng_binomial(rng, -1, out, 4, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_binomial negative-count status");
    ASSERT_EQ_INT((int)fb_rng_binomial(rng, 1, out, 4, -0.1), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_binomial negative-probability status");
    ASSERT_EQ_INT((int)fb_rng_binomial(rng, 1, out, 4, 1.1), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_binomial probability-above-one status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_binomial_basic");
    test_fb_rng_binomial_deterministic_bounded_samples();
    test_fb_rng_binomial_invalid_args();
    print_test_summary("fb_rng_binomial_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
