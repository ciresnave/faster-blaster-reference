#include "fb_rng.h"
#include "test_common.h"
#include <math.h>

static void test_fb_rng_poisson_deterministic_integer_samples(void) {
    TEST_CASE("fb_rng_poisson produces deterministic integer-like samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 101ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_poisson first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 101ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_poisson second create status");

    ASSERT_EQ_INT((int)fb_rng_poisson(rng_a, 6, out_a, 4.0), (int)FB_STATUS_SUCCESS,
                  "fb_rng_poisson first status");
    ASSERT_EQ_INT((int)fb_rng_poisson(rng_b, 6, out_b, 4.0), (int)FB_STATUS_SUCCESS,
                  "fb_rng_poisson second status");

    for (int i = 0; i < 6; ++i) {
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_poisson same-seed sample matches");
        ASSERT_TRUE(out_a[i] >= 0.0F, "fb_rng_poisson sample nonnegative");
        ASSERT_TRUE(fabsf(out_a[i] - roundf(out_a[i])) < 1e-4F, "fb_rng_poisson sample is integer-like");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_poisson_invalid_args(void) {
    TEST_CASE("fb_rng_poisson rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 5ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_poisson invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_poisson(NULL, 1, out, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_poisson null-state status");
    ASSERT_EQ_INT((int)fb_rng_poisson(rng, 1, NULL, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_poisson null-output status");
    ASSERT_EQ_INT((int)fb_rng_poisson(rng, -1, out, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_poisson negative-count status");
    ASSERT_EQ_INT((int)fb_rng_poisson(rng, 1, out, -1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_poisson negative-lambda status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_poisson_basic");
    test_fb_rng_poisson_deterministic_integer_samples();
    test_fb_rng_poisson_invalid_args();
    print_test_summary("fb_rng_poisson_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
