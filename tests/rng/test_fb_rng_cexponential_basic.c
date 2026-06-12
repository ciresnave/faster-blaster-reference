#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cexponential_deterministic_positive_samples(void) {
    TEST_CASE("fb_rng_cexponential produces deterministic positive samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1341ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cexponential first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1341ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cexponential second create status");

    ASSERT_EQ_INT((int)fb_rng_cexponential(rng_a, 6, out_a, 2.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cexponential first status");
    ASSERT_EQ_INT((int)fb_rng_cexponential(rng_b, 6, out_b, 2.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cexponential second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_cexponential same-seed real component matches",
        "fb_rng_cexponential same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_cexponential keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(crealf(out_a[i]) > 0.0F, "fb_rng_cexponential sample is positive");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cexponential_invalid_args(void) {
    TEST_CASE("fb_rng_cexponential rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 1342ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cexponential invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cexponential(NULL, 1, out, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cexponential null-state status");
    ASSERT_EQ_INT((int)fb_rng_cexponential(rng, 1, NULL, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cexponential null-output status");
    ASSERT_EQ_INT((int)fb_rng_cexponential(rng, -1, out, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cexponential negative-count status");
    ASSERT_EQ_INT((int)fb_rng_cexponential(rng, 1, out, 0.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cexponential zero-lambda status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cexponential_basic");
    test_fb_rng_cexponential_deterministic_positive_samples();
    test_fb_rng_cexponential_invalid_args();
    print_test_summary("fb_rng_cexponential_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}