#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cgaussian_deterministic_samples(void) {
    TEST_CASE("fb_rng_cgaussian produces deterministic samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[6] = {0.0F};
    float _Complex out_b[6] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1371ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgaussian first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1371ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgaussian second create status");

    ASSERT_EQ_INT((int)fb_rng_cgaussian(rng_a, 6, out_a, 0.5F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgaussian first status");
    ASSERT_EQ_INT((int)fb_rng_cgaussian(rng_b, 6, out_b, 0.5F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgaussian second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 6, 1e-6F,
        "fb_rng_cgaussian same-seed real component matches",
        "fb_rng_cgaussian same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 6, 1e-6F,
        "fb_rng_cgaussian keeps the imaginary component at zero for real-valued parameters");
    ASSERT_TRUE(fb_rng_test_complex_float_real_values_vary(out_a, 6, 1e-6F),
                "fb_rng_cgaussian samples vary across draws");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cgaussian_invalid_args(void) {
    TEST_CASE("fb_rng_cgaussian rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 1372ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cgaussian invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cgaussian(NULL, 1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgaussian null-state status");
    ASSERT_EQ_INT((int)fb_rng_cgaussian(rng, 1, NULL, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgaussian null-output status");
    ASSERT_EQ_INT((int)fb_rng_cgaussian(rng, -1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cgaussian negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cgaussian_basic");
    test_fb_rng_cgaussian_deterministic_samples();
    test_fb_rng_cgaussian_invalid_args();
    print_test_summary("fb_rng_cgaussian_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}