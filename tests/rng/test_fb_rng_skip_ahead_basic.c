#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_skip_ahead_matches_philox_block_advance(void) {
    TEST_CASE("fb_rng_skip_ahead on Philox matches advancing one counter block");

    fb_rng_state_t *reference = NULL;
    fb_rng_state_t *skipped = NULL;
    uint32_t discard[4] = {0U, 0U, 0U, 0U};
    uint32_t expected[4] = {0U, 0U, 0U, 0U};
    uint32_t actual[4] = {0U, 0U, 0U, 0U};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&reference, 5ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead create reference Philox state");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&skipped, 5ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead create skipped Philox state");

    fb_rng_philox_next4(reference, discard);
    fb_rng_philox_next4(reference, expected);
    ASSERT_EQ_INT((int)fb_rng_skip_ahead(skipped, 1ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead Philox status");
    fb_rng_philox_next4(skipped, actual);

    for (int i = 0; i < 4; ++i)
        ASSERT_EQ_INT((int)actual[i], (int)expected[i], "fb_rng_skip_ahead Philox block matches");

    fb_rng_destroy(reference);
    fb_rng_destroy(skipped);
}

static void test_fb_rng_skip_ahead_matches_discarded_mt19937_draws(void) {
    TEST_CASE("fb_rng_skip_ahead on MT19937 matches discarded draws");

    fb_rng_state_t *reference = NULL;
    fb_rng_state_t *skipped = NULL;
    float expected = 0.0F;
    float actual = 0.0F;

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&reference, 22ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead create reference MT19937 state");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&skipped, 22ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead create skipped MT19937 state");

    for (int i = 0; i < 3; ++i)
        (void)fb_rng_next_float(reference);
    expected = fb_rng_next_float(reference);

    ASSERT_EQ_INT((int)fb_rng_skip_ahead(skipped, 3ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_skip_ahead MT19937 status");
    actual = fb_rng_next_float(skipped);
    ASSERT_EQ_FLT(actual, expected, 1e-7F, "fb_rng_skip_ahead MT19937 sample matches");

    fb_rng_destroy(reference);
    fb_rng_destroy(skipped);
}

int main(void) {
    TEST_SUITE("fb_rng_skip_ahead_basic");
    test_fb_rng_skip_ahead_matches_philox_block_advance();
    test_fb_rng_skip_ahead_matches_discarded_mt19937_draws();
    print_test_summary("fb_rng_skip_ahead_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
