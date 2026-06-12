#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_d_cauchy_deterministic_varying_samples(void) {
    TEST_CASE("fb_rng_d_cauchy produces deterministic varying samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    double out_a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double out_b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int varies = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 2331ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_cauchy first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 2331ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_cauchy second create status");

    ASSERT_EQ_INT((int)fb_rng_d_cauchy(rng_a, 6, 0.0, 1.0, out_a), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_cauchy first status");
    ASSERT_EQ_INT((int)fb_rng_d_cauchy(rng_b, 6, 0.0, 1.0, out_b), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_cauchy second status");

    ASSERT_TRUE(compare_double_array_ieee(out_a, out_b, 6, 0.0),
                "fb_rng_d_cauchy same-seed samples match");

    for (int i = 1; i < 6; ++i) {
        if (out_a[i] != out_a[0]) {
            varies = 1;
            break;
        }
    }
    ASSERT_TRUE(varies, "fb_rng_d_cauchy samples vary across draws");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_d_cauchy_invalid_args(void) {
    TEST_CASE("fb_rng_d_cauchy rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    double out[1] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 2332ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_d_cauchy invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_d_cauchy(NULL, 1, 0.0, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_cauchy null-state status");
    ASSERT_EQ_INT((int)fb_rng_d_cauchy(rng, 1, 0.0, 1.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_cauchy null-output status");
    ASSERT_EQ_INT((int)fb_rng_d_cauchy(rng, -1, 0.0, 1.0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_d_cauchy negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_d_cauchy_basic");
    test_fb_rng_d_cauchy_deterministic_varying_samples();
    test_fb_rng_d_cauchy_invalid_args();
    print_test_summary("fb_rng_d_cauchy_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}