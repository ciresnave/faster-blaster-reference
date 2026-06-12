#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_d_bernoulli_deterministic_binary_samples(void) {
    TEST_CASE("fb_rng_d_bernoulli produces deterministic binary samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    double out_a[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_b[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 2301ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_bernoulli first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 2301ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_bernoulli second create status");

    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng_a, 8, 0.25, out_a), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_bernoulli first status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng_b, 8, 0.25, out_b), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_bernoulli second status");

    ASSERT_TRUE(compare_double_array_ieee(out_a, out_b, 8, 0.0),
                "fb_rng_d_bernoulli same-seed samples match");

    for (int i = 0; i < 8; ++i)
        ASSERT_TRUE(out_a[i] == 0.0 || out_a[i] == 1.0,
                    "fb_rng_d_bernoulli sample is binary");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_d_bernoulli_invalid_args(void) {
    TEST_CASE("fb_rng_d_bernoulli rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 2302ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_bernoulli invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(NULL, 1, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_bernoulli null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng, 1, 0.5, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_bernoulli null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng, -1, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_bernoulli negative-count status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng, 1, -0.1, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_bernoulli negative-probability status");
    ASSERT_EQ_INT((int)fb_rng_d_bernoulli(rng, 1, 1.1, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_bernoulli probability-above-one status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_bernoulli_basic");
    test_fb_rng_d_bernoulli_deterministic_binary_samples();
    test_fb_rng_d_bernoulli_invalid_args();
    print_test_summary("fb_rng_d_bernoulli_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}