#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cbeta_deterministic_unit_interval_samples(void) {
    TEST_CASE("fb_rng_cbeta produces deterministic samples in the unit interval for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1311ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbeta first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1311ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbeta second create status");

    ASSERT_EQ_INT((int)fb_rng_cbeta(rng_a, 6, out_a, 0.75F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbeta first status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(rng_b, 6, out_b, 0.75F, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbeta second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_cbeta same-seed real component matches",
        "fb_rng_cbeta same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_cbeta keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(crealf(out_a[i]) > 0.0F && crealf(out_a[i]) < 1.0F,
                    "fb_rng_cbeta sample stays inside (0,1)");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cbeta_invalid_args(void) {
    TEST_CASE("fb_rng_cbeta rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 1312ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbeta invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(NULL, 1, out, 0.75F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbeta null-state status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(rng, 1, NULL, 0.75F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbeta null-output status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(rng, -1, out, 0.75F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbeta negative-count status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(rng, 1, out, 0.0F, 0.5F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbeta nonpositive-alpha status");
    ASSERT_EQ_INT((int)fb_rng_cbeta(rng, 1, out, 0.75F, 0.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbeta nonpositive-beta status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cbeta_basic");
    test_fb_rng_cbeta_deterministic_unit_interval_samples();
    test_fb_rng_cbeta_invalid_args();
    print_test_summary("fb_rng_cbeta_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}