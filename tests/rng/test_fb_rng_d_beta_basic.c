#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_d_beta_deterministic_unit_interval_samples(void) {
    TEST_CASE("fb_rng_d_beta produces deterministic samples in the unit interval for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    double out_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 2311ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_beta first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 2311ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_beta second create status");

    ASSERT_EQ_INT((int)fb_rng_d_beta(rng_a, 6, 2.0, 3.0, out_a), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_beta first status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(rng_b, 6, 2.0, 3.0, out_b), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_beta second status");

    ASSERT_TRUE(compare_double_array_ieee(out_a, out_b, 6, 0.0),
                "fb_rng_d_beta same-seed samples match");

    for (int i = 0; i < 6; ++i)
        ASSERT_TRUE(out_a[i] > 0.0 && out_a[i] < 1.0,
                    "fb_rng_d_beta sample stays inside (0,1)");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_d_beta_invalid_args(void) {
    TEST_CASE("fb_rng_d_beta rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 2312ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_beta invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(NULL, 1, 2.0, 3.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_beta null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(rng, 1, 2.0, 3.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_beta null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(rng, -1, 2.0, 3.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_beta negative-count status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(rng, 1, 0.0, 3.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_beta nonpositive-alpha status");
    ASSERT_EQ_INT((int)fb_rng_d_beta(rng, 1, 2.0, 0.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_beta nonpositive-beta status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_beta_basic");
    test_fb_rng_d_beta_deterministic_unit_interval_samples();
    test_fb_rng_d_beta_invalid_args();
    print_test_summary("fb_rng_d_beta_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}