#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_lognormal_deterministic_positive_samples(void) {
    TEST_CASE("fb_rng_lognormal produces deterministic positive samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 701ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_lognormal first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 701ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_lognormal second create status");

    ASSERT_EQ_INT((int)fb_rng_lognormal(rng_a, 6, out_a, 0.0F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_lognormal first status");
    ASSERT_EQ_INT((int)fb_rng_lognormal(rng_b, 6, out_b, 0.0F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_lognormal second status");

    for (int i = 0; i < 6; ++i) {
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_lognormal same-seed sample matches");
        ASSERT_TRUE(out_a[i] > 0.0F, "fb_rng_lognormal sample is positive");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_lognormal_invalid_args(void) {
    TEST_CASE("fb_rng_lognormal rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 702ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_lognormal invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_lognormal(NULL, 1, out, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_lognormal null-state status");
    ASSERT_EQ_INT((int)fb_rng_lognormal(rng, 1, NULL, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_lognormal null-output status");
    ASSERT_EQ_INT((int)fb_rng_lognormal(rng, -1, out, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_lognormal negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_lognormal_basic");
    test_fb_rng_lognormal_deterministic_positive_samples();
    test_fb_rng_lognormal_invalid_args();
    print_test_summary("fb_rng_lognormal_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
