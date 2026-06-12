#include "fb_rng.h"
#include "test_common.h"

#include <math.h>

static void test_fb_rng_d_lognormal_matches_wrapper_and_same_seed(void) {
    TEST_CASE("fb_rng_d_lognormal matches the public wrapper and is deterministic for the same seed");

    fb_rng_state_t *rng_internal_a = NULL;
    fb_rng_state_t *rng_internal_b = NULL;
    fb_rng_state_t *rng_wrapper = NULL;
    double out_internal_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_internal_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_wrapper[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_a, 2371ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_lognormal first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_b, 2371ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_lognormal second create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_wrapper, 2371ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_lognormal wrapper create status");

    ASSERT_EQ_INT((int)fb_rng_d_lognormal(rng_internal_a, 6, 0.0, 0.5, out_internal_a),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_lognormal first status");
    ASSERT_EQ_INT((int)fb_rng_d_lognormal(rng_internal_b, 6, 0.0, 0.5, out_internal_b),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_lognormal second status");
    ASSERT_EQ_INT((int)fb_rng_dlognormal(rng_wrapper, 6, out_wrapper, 0.0, 0.5),
                  (int)FB_STATUS_SUCCESS, "fb_rng_dlognormal wrapper status");

    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_internal_b, 6, 0.0),
                "fb_rng_d_lognormal same-seed exact-stem samples match");
    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_wrapper, 6, 0.0),
                "fb_rng_d_lognormal matches wrapper output for the same seed");

    for (int i = 0; i < 6; ++i) {
        ASSERT_TRUE(isfinite(out_internal_a[i]), "fb_rng_d_lognormal sample stays finite");
        ASSERT_TRUE(out_internal_a[i] > 0.0, "fb_rng_d_lognormal sample is positive");
    }

    fb_rng_destroy(rng_internal_a);
    fb_rng_destroy(rng_internal_b);
    fb_rng_destroy(rng_wrapper);
}

static void test_fb_rng_d_lognormal_invalid_args(void) {
    TEST_CASE("fb_rng_d_lognormal rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 2372ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_lognormal invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_lognormal(NULL, 1, 0.0, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_lognormal null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_lognormal(rng, 1, 0.0, 0.5, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_lognormal null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_lognormal(rng, -1, 0.0, 0.5, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_lognormal negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_lognormal_basic");
    test_fb_rng_d_lognormal_matches_wrapper_and_same_seed();
    test_fb_rng_d_lognormal_invalid_args();
    print_test_summary("fb_rng_d_lognormal_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}