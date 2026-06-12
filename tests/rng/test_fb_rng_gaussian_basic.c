#include "fb_rng.h"
#include "test_common.h"
#include <math.h>

static void test_fb_rng_gaussian_deterministic_samples(void) {
    TEST_CASE("fb_rng_gaussian produces deterministic samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 777ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 777ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian second create status");

    ASSERT_EQ_INT((int)fb_rng_gaussian(rng_a, 6, out_a, 0.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian first status");
    ASSERT_EQ_INT((int)fb_rng_gaussian(rng_b, 6, out_b, 0.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian second status");

    for (int i = 0; i < 6; ++i)
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_gaussian same-seed sample matches");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_gaussian_distribution_shape(void) {
    TEST_CASE("fb_rng_gaussian stays centered around the requested mean");

    fb_rng_state_t *rng = NULL;
    float out[256];
    float sum = 0.0F;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 778ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian shape create status");
    ASSERT_EQ_INT((int)fb_rng_gaussian(rng, 256, out, 0.5F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian shape status");

    for (int i = 0; i < 256; ++i)
        sum += out[i];
    ASSERT_TRUE(fabsf(sum / 256.0F - 0.5F) < 0.3F, "fb_rng_gaussian sample mean stays near requested mean");

    fb_rng_destroy(rng);
}

static void test_fb_rng_gaussian_invalid_args(void) {
    TEST_CASE("fb_rng_gaussian rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 779ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_gaussian invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_gaussian(NULL, 1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_gaussian null-state status");
    ASSERT_EQ_INT((int)fb_rng_gaussian(rng, 1, NULL, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_gaussian null-output status");
    ASSERT_EQ_INT((int)fb_rng_gaussian(rng, -1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_gaussian negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_gaussian_basic");
    test_fb_rng_gaussian_deterministic_samples();
    test_fb_rng_gaussian_distribution_shape();
    test_fb_rng_gaussian_invalid_args();
    print_test_summary("fb_rng_gaussian_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
