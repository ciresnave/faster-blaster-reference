#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_cauchy_deterministic_varying_samples(void) {
    TEST_CASE("fb_rng_cauchy produces deterministic varying samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int varies = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 801ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cauchy first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 801ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cauchy second create status");

    ASSERT_EQ_INT((int)fb_rng_cauchy(rng_a, 6, out_a, 0.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cauchy first status");
    ASSERT_EQ_INT((int)fb_rng_cauchy(rng_b, 6, out_b, 0.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cauchy second status");

    for (int i = 0; i < 6; ++i)
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_cauchy same-seed sample matches");

    for (int i = 1; i < 6; ++i) {
        if (out_a[i] != out_a[0]) {
            varies = 1;
            break;
        }
    }
    ASSERT_TRUE(varies, "fb_rng_cauchy samples vary across draws");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_cauchy_invalid_args(void) {
    TEST_CASE("fb_rng_cauchy rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 802ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_cauchy invalid-arg create status");
    ASSERT_EQ_INT((int)fb_rng_cauchy(NULL, 1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cauchy null-state status");
    ASSERT_EQ_INT((int)fb_rng_cauchy(rng, 1, NULL, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cauchy null-output status");
    ASSERT_EQ_INT((int)fb_rng_cauchy(rng, -1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_cauchy negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_cauchy_basic");
    test_fb_rng_cauchy_deterministic_varying_samples();
    test_fb_rng_cauchy_invalid_args();
    print_test_summary("fb_rng_cauchy_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
