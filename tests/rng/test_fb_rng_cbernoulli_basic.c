#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

static void test_fb_rng_cbernoulli_deterministic_binary_samples(void) {
    TEST_CASE("fb_rng_cbernoulli produces deterministic binary samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[8] = {0.0F};
    float _Complex out_b[8] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 1301ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbernoulli first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 1301ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbernoulli second create status");

    ASSERT_EQ_INT((int)fb_rng_cbernoulli(rng_a, 8, out_a, 0.25), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbernoulli first status");
    ASSERT_EQ_INT((int)fb_rng_cbernoulli(rng_b, 8, out_b, 0.25), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbernoulli second status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, 8, 1e-6F,
        "fb_rng_cbernoulli same-seed real component matches",
        "fb_rng_cbernoulli same-seed imaginary component matches");
    fb_rng_test_assert_complex_float_imag_zero(
        out_a, 8, 1e-6F,
        "fb_rng_cbernoulli keeps the imaginary component at zero for real-valued parameters");

    for (int i = 0; i < 8; ++i) {
        ASSERT_TRUE(crealf(out_a[i]) == 0.0F || crealf(out_a[i]) == 1.0F,
                    "fb_rng_cbernoulli sample is binary");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cbernoulli_invalid_args(void) {
    TEST_CASE("fb_rng_cbernoulli rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 1302ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cbernoulli invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cbernoulli(NULL, 1, out, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbernoulli null-state status");
    ASSERT_EQ_INT((int)fb_rng_cbernoulli(rng, 1, NULL, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbernoulli null-output status");
    ASSERT_EQ_INT((int)fb_rng_cbernoulli(rng, -1, out, 0.5), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cbernoulli negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cbernoulli_basic");
    test_fb_rng_cbernoulli_deterministic_binary_samples();
    test_fb_rng_cbernoulli_invalid_args();
    print_test_summary("fb_rng_cbernoulli_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}