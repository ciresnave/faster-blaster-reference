#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cpoisson_deterministic_integer_samples(void) {
    TEST_CASE("fb_rng_cpoisson produces deterministic integer-like samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 1391ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cpoisson first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 1391ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cpoisson second create status");

    ASSERT_EQ_INT((int)fb_rng_cpoisson(rng_a, 6, out_a, 4.0), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cpoisson first status");
    ASSERT_EQ_INT((int)fb_rng_cpoisson(rng_b, 6, out_b, 4.0), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cpoisson second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_cpoisson same-seed real component matches",
        "fb_rng_cpoisson same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_cpoisson keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 6; ++i) {
        ASSERT_TRUE(crealf(out_a[i]) >= 0.0F, "fb_rng_cpoisson sample is nonnegative");
        ASSERT_TRUE(fabsf(crealf(out_a[i]) - roundf(crealf(out_a[i]))) < 1e-4F,
                    "fb_rng_cpoisson sample is integer-like");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cpoisson_invalid_args(void) {
    TEST_CASE("fb_rng_cpoisson rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 1392ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cpoisson invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cpoisson(NULL, 1, out, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cpoisson null-state status");
    ASSERT_EQ_INT((int)fb_rng_cpoisson(rng, 1, NULL, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cpoisson null-output status");
    ASSERT_EQ_INT((int)fb_rng_cpoisson(rng, -1, out, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cpoisson negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cpoisson_basic");
    test_fb_rng_cpoisson_deterministic_integer_samples();
    test_fb_rng_cpoisson_invalid_args();
    print_test_summary("fb_rng_cpoisson_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}