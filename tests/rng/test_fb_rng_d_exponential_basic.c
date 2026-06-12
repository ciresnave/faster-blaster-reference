#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_d_exponential_matches_wrapper_and_same_seed(void) {
    TEST_CASE("fb_rng_d_exponential matches the public wrapper and is deterministic for the same seed");

    fb_rng_state_t *rng_internal_a = NULL;
    fb_rng_state_t *rng_internal_b = NULL;
    fb_rng_state_t *rng_wrapper = NULL;
    double out_internal_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_internal_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_wrapper[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_a, 2341ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_exponential first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_b, 2341ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_exponential second create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_wrapper, 2341ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_exponential wrapper create status");

    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng_internal_a, 6, 2.0, out_internal_a),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_exponential first status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng_internal_b, 6, 2.0, out_internal_b),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_exponential second status");
    ASSERT_EQ_INT((int)fb_rng_dexponential(rng_wrapper, 6, out_wrapper, 2.0),
                  (int)FB_STATUS_SUCCESS, "fb_rng_dexponential wrapper status");

    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_internal_b, 6, 0.0),
                "fb_rng_d_exponential same-seed exact-stem samples match");
    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_wrapper, 6, 0.0),
                "fb_rng_d_exponential matches wrapper output for the same seed");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(out_internal_a[i] > 0.0, "fb_rng_d_exponential sample is positive");

    fb_rng_destroy(rng_internal_a);
    fb_rng_destroy(rng_internal_b);
    fb_rng_destroy(rng_wrapper);
}

static void test_fb_rng_d_exponential_invalid_args(void) {
    TEST_CASE("fb_rng_d_exponential rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 2342ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_exponential invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(NULL, 1, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_exponential null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng, 1, 1.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_exponential null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng, -1, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_exponential negative-count status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng, 1, 0.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_exponential zero-lambda status");
    ASSERT_EQ_INT((int)fb_rng_d_exponential(rng, 1, -1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_exponential negative-lambda status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_exponential_basic");
    test_fb_rng_d_exponential_matches_wrapper_and_same_seed();
    test_fb_rng_d_exponential_invalid_args();
    print_test_summary("fb_rng_d_exponential_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}