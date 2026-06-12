#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_uniform_deterministic_range(void) {
    TEST_CASE("fb_rng_uniform produces deterministic in-range samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float out_b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 42ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform create first philox state");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 42ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform create second philox state");

    ASSERT_EQ_INT((int)fb_rng_uniform(rng_a, 4, out_a, -1.0F, 2.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform first status");
    ASSERT_EQ_INT((int)fb_rng_uniform(rng_b, 4, out_b, -1.0F, 2.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform second status");

    for (int i = 0; i < 4; ++i) {
        ASSERT_TRUE(out_a[i] >= -1.0F && out_a[i] <= 2.0F, "fb_rng_uniform sample in requested range");
        ASSERT_EQ_FLT(out_a[i], out_b[i], 1e-7F, "fb_rng_uniform same-seed sample matches");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_uniform_zero_count(void) {
    TEST_CASE("fb_rng_uniform allows zero-length output without touching the buffer");

    fb_rng_state_t *rng = NULL;
    float out[2] = {3.0F, 4.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 7ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform zero-count create state");
    ASSERT_EQ_INT((int)fb_rng_uniform(rng, 0, out, 0.0F, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform zero-count status");
    ASSERT_EQ_FLT(out[0], 3.0F, 1e-7F, "fb_rng_uniform zero-count preserves first element");
    ASSERT_EQ_FLT(out[1], 4.0F, 1e-7F, "fb_rng_uniform zero-count preserves second element");

    fb_rng_destroy(rng);
}

static void test_fb_rng_uniform_invalid_args(void) {
    TEST_CASE("fb_rng_uniform rejects invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 99ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_uniform invalid-arg create state");
    ASSERT_EQ_INT((int)fb_rng_uniform(NULL, 1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_uniform null-state status");
    ASSERT_EQ_INT((int)fb_rng_uniform(rng, 1, NULL, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_uniform null-output status");
    ASSERT_EQ_INT((int)fb_rng_uniform(rng, -1, out, 0.0F, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_rng_uniform negative-count status");

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_uniform_basic");
    test_fb_rng_uniform_deterministic_range();
    test_fb_rng_uniform_zero_count();
    test_fb_rng_uniform_invalid_args();
    print_test_summary("fb_rng_uniform_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
