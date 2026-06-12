#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_bernoulli_deterministic_binary_samples(void) {
    TEST_CASE("fb_rng_bernoulli produces deterministic binary samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 303ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_bernoulli first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 303ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_bernoulli second create status");

    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng_a, 8, out_a, 0.25), (int)FB_STATUS_SUCCESS,
                  "fb_rng_bernoulli first status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng_b, 8, out_b, 0.25), (int)FB_STATUS_SUCCESS,
                  "fb_rng_bernoulli second status");

    for (int i = 0; i < 8; ++i) {
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_bernoulli same-seed sample matches");
        ASSERT_TRUE(out_a[i] == 0.0F || out_a[i] == 1.0F, "fb_rng_bernoulli sample is binary");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_bernoulli_invalid_args(void) {
    TEST_CASE("fb_rng_bernoulli rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 7ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_bernoulli invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(NULL, 1, out, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_bernoulli null-state status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng, 1, NULL, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_bernoulli null-output status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng, -1, out, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_bernoulli negative-count status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng, 1, out, -0.1), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_bernoulli negative-probability status");
    ASSERT_EQ_INT((int)fb_rng_bernoulli(rng, 1, out, 1.1), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_bernoulli probability-above-one status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_bernoulli_basic");
    test_fb_rng_bernoulli_deterministic_binary_samples();
    test_fb_rng_bernoulli_invalid_args();
    print_test_summary("fb_rng_bernoulli_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
