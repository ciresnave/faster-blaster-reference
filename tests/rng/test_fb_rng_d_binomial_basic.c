#include "fb_rng.h"
#include "test_common.h"

#include <math.h>

static void test_fb_rng_d_binomial_deterministic_bounded_samples(void) {
    TEST_CASE("fb_rng_d_binomial produces deterministic bounded samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    double out_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const int n_trials = 10;

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 2321ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_binomial first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 2321ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_binomial second create status");

    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng_a, 6, n_trials, 0.5, out_a),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_binomial first status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng_b, 6, n_trials, 0.5, out_b),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_binomial second status");

    ASSERT_TRUE(compare_double_array_ieee(out_a, out_b, 6, 0.0),
                "fb_rng_d_binomial same-seed samples match");

    for (int i = 0; i < 6; ++i) {
        ASSERT_TRUE(out_a[i] >= 0.0 && out_a[i] <= (double)n_trials,
                    "fb_rng_d_binomial sample stays within trial bounds");
        ASSERT_TRUE(fabs(out_a[i] - round(out_a[i])) < 1e-12,
                    "fb_rng_d_binomial sample is integer-like");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_d_binomial_invalid_args(void) {
    TEST_CASE("fb_rng_d_binomial rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 2322ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_binomial invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(NULL, 1, 4, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_binomial null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng, 1, 4, 0.5, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_binomial null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng, -1, 4, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_binomial negative-count status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng, 1, 4, -0.1, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_binomial negative-probability status");
    ASSERT_EQ_INT((int)fb_rng_d_binomial(rng, 1, 4, 1.1, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_binomial probability-above-one status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_binomial_basic");
    test_fb_rng_d_binomial_deterministic_bounded_samples();
    test_fb_rng_d_binomial_invalid_args();
    print_test_summary("fb_rng_d_binomial_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}