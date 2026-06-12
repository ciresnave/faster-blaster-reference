#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_beta_deterministic_unit_interval_samples(void) {
    TEST_CASE("fb_rng_beta produces deterministic samples in the unit interval for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 501ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_beta first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 501ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_beta second create status");

    ASSERT_EQ_INT((int)fb_rng_beta(rng_a, 6, out_a, 2.0F, 3.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_beta first status");
    ASSERT_EQ_INT((int)fb_rng_beta(rng_b, 6, out_b, 2.0F, 3.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_beta second status");

    for (int i = 0; i < 6; ++i) {
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_beta same-seed sample matches");
        ASSERT_TRUE(out_a[i] > 0.0F && out_a[i] < 1.0F, "fb_rng_beta sample stays inside (0,1)");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_beta_invalid_args(void) {
    TEST_CASE("fb_rng_beta rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 502ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_beta invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_beta(NULL, 1, out, 2.0F, 3.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_beta null-state status");
    ASSERT_EQ_INT((int)fb_rng_beta(rng, 1, NULL, 2.0F, 3.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_beta null-output status");
    ASSERT_EQ_INT((int)fb_rng_beta(rng, -1, out, 2.0F, 3.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_beta negative-count status");
    ASSERT_EQ_INT((int)fb_rng_beta(rng, 1, out, 0.0F, 3.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_beta nonpositive-alpha status");
    ASSERT_EQ_INT((int)fb_rng_beta(rng, 1, out, 2.0F, 0.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_beta nonpositive-beta status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_beta_basic");
    test_fb_rng_beta_deterministic_unit_interval_samples();
    test_fb_rng_beta_invalid_args();
    print_test_summary("fb_rng_beta_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
