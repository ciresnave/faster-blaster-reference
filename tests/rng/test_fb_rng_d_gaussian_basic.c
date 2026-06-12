#include "fb_rng.h"
#include "test_common.h"

#include <math.h>

static void test_fb_rng_d_gaussian_matches_wrapper_and_same_seed(void) {
    TEST_CASE("fb_rng_d_gaussian matches the public wrapper and is deterministic for the same seed");

    fb_rng_state_t *rng_internal_a = NULL;
    fb_rng_state_t *rng_internal_b = NULL;
    fb_rng_state_t *rng_wrapper = NULL;
    double out_internal_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_internal_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_wrapper[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int varies = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_a, 2361ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_gaussian first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_internal_b, 2361ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_gaussian second create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_wrapper, 2361ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_gaussian wrapper create status");

    ASSERT_EQ_INT((int)fb_rng_d_gaussian(rng_internal_a, 6, 0.5, 1.0, out_internal_a),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_gaussian first status");
    ASSERT_EQ_INT((int)fb_rng_d_gaussian(rng_internal_b, 6, 0.5, 1.0, out_internal_b),
                  (int)FB_STATUS_SUCCESS, "fb_rng_d_gaussian second status");
    ASSERT_EQ_INT((int)fb_rng_dgaussian(rng_wrapper, 6, out_wrapper, 0.5, 1.0),
                  (int)FB_STATUS_SUCCESS, "fb_rng_dgaussian wrapper status");

    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_internal_b, 6, 0.0),
                "fb_rng_d_gaussian same-seed exact-stem samples match");
    ASSERT_TRUE(compare_double_array_ieee(out_internal_a, out_wrapper, 6, 0.0),
                "fb_rng_d_gaussian matches wrapper output for the same seed");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(isfinite(out_internal_a[i]), "fb_rng_d_gaussian sample stays finite");

    for (int i = 1; i < 6; ++i) {
        if (out_internal_a[i] != out_internal_a[0]) {
            varies = 1;
            break;
        }
    }
    ASSERT_TRUE(varies, "fb_rng_d_gaussian samples vary across draws");

    fb_rng_destroy(rng_internal_a);
    fb_rng_destroy(rng_internal_b);
    fb_rng_destroy(rng_wrapper);
}

static void test_fb_rng_d_gaussian_invalid_args(void) {
    TEST_CASE("fb_rng_d_gaussian rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 2362ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_gaussian invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_gaussian(NULL, 1, 0.5, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_gaussian null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_gaussian(rng, 1, 0.5, 1.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_gaussian null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_gaussian(rng, -1, 0.5, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_gaussian negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_gaussian_basic");
    test_fb_rng_d_gaussian_matches_wrapper_and_same_seed();
    test_fb_rng_d_gaussian_invalid_args();
    print_test_summary("fb_rng_d_gaussian_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}