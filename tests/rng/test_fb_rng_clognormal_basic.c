#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_clognormal_deterministic_positive_samples(void) {
    TEST_CASE("fb_rng_clognormal produces deterministic positive samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1381ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_clognormal first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1381ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_clognormal second create status");

    ASSERT_EQ_INT((int)fb_rng_clognormal(rng_a, 6, out_a, 0.0F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_clognormal first status");
    ASSERT_EQ_INT((int)fb_rng_clognormal(rng_b, 6, out_b, 0.0F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_clognormal second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_clognormal same-seed real component matches",
        "fb_rng_clognormal same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_clognormal keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(crealf(out_a[i]) > 0.0F, "fb_rng_clognormal sample is positive");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_clognormal_invalid_args(void) {
    TEST_CASE("fb_rng_clognormal rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 1382ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_clognormal invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_clognormal(NULL, 1, out, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_clognormal null-state status");
    ASSERT_EQ_INT((int)fb_rng_clognormal(rng, 1, NULL, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_clognormal null-output status");
    ASSERT_EQ_INT((int)fb_rng_clognormal(rng, -1, out, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_clognormal negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_clognormal_basic");
    test_fb_rng_clognormal_deterministic_positive_samples();
    test_fb_rng_clognormal_invalid_args();
    print_test_summary("fb_rng_clognormal_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}