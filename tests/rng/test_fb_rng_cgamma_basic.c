#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cgamma_deterministic_positive_samples(void) {
    TEST_CASE("fb_rng_cgamma produces deterministic positive samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1351ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgamma first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1351ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgamma second create status");

    ASSERT_EQ_INT((int)fb_rng_cgamma(rng_a, 6, out_a, 2.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgamma first status");
    ASSERT_EQ_INT((int)fb_rng_cgamma(rng_b, 6, out_b, 2.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgamma second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_cgamma same-seed real component matches",
        "fb_rng_cgamma same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_cgamma keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(crealf(out_a[i]) > 0.0F, "fb_rng_cgamma sample is positive");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cgamma_invalid_args(void) {
    TEST_CASE("fb_rng_cgamma rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 1352ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgamma invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cgamma(NULL, 1, out, 2.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgamma null-state status");
    ASSERT_EQ_INT((int)fb_rng_cgamma(rng, 1, NULL, 2.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgamma null-output status");
    ASSERT_EQ_INT((int)fb_rng_cgamma(rng, -1, out, 2.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgamma negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cgamma_basic");
    test_fb_rng_cgamma_deterministic_positive_samples();
    test_fb_rng_cgamma_invalid_args();
    print_test_summary("fb_rng_cgamma_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}