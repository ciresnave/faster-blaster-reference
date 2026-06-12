#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_destroy_accepts_null_state(void) {
    TEST_CASE("fb_rng_destroy accepts a NULL state");

    fb_rng_destroy(NULL);
    ASSERT_TRUE(1, "fb_rng_destroy NULL did not crash");
}

static void test_fb_rng_destroy_releases_created_states(void) {
    TEST_CASE("fb_rng_destroy releases created states across generator types");

    fb_rng_state_t *philox = NULL;
    fb_rng_state_t *mt19937 = NULL;
    fb_rng_state_t *pcg = NULL;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&philox, 321ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_destroy philox create status");
    ASSERT_TRUE(philox != NULL, "fb_rng_destroy philox state is non-null");
    fb_rng_destroy(philox);

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&mt19937, 322ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_destroy mt19937 create status");
    ASSERT_TRUE(mt19937 != NULL, "fb_rng_destroy mt19937 state is non-null");
    fb_rng_destroy(mt19937);

    ASSERT_EQ_INT((int)fb_rng_create_pcg(&pcg, 323ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_destroy pcg create status");
    ASSERT_TRUE(pcg != NULL, "fb_rng_destroy pcg state is non-null");
    fb_rng_destroy(pcg);
}

static void test_fb_rng_destroy_preserves_same_seed_recreation_behavior(void) {
    TEST_CASE("fb_rng_destroy allows same-seed recreation to reproduce the first sample");

    fb_rng_state_t *first = NULL;
    fb_rng_state_t *second = NULL;
    float first_sample = 0.0F;
    float second_sample = 0.0F;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&first, 4242ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_destroy first philox create status");
    ASSERT_EQ_INT((int)fb_rng_suniform(first, 1, &first_sample, 0.0F, 1.0F),
                  (int)FB_STATUS_SUCCESS, "fb_rng_destroy first sample status");
    fb_rng_destroy(first);

    ASSERT_EQ_INT((int)fb_rng_create_philox(&second, 4242ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_destroy second philox create status");
    ASSERT_EQ_INT((int)fb_rng_suniform(second, 1, &second_sample, 0.0F, 1.0F),
                  (int)FB_STATUS_SUCCESS, "fb_rng_destroy second sample status");
    ASSERT_EQ_FLT(first_sample, second_sample, 0.0F,
                  "fb_rng_destroy recreation reproduces the first draw");

    fb_rng_destroy(second);
}

int main(void) {
    TEST_SUITE("fb_rng_destroy_basic");
    test_fb_rng_destroy_accepts_null_state();
    test_fb_rng_destroy_releases_created_states();
    test_fb_rng_destroy_preserves_same_seed_recreation_behavior();
    print_test_summary("fb_rng_destroy_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}