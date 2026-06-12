#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_philox_next4_deterministic_blocks(void) {
    TEST_CASE("fb_rng_philox_next4 produces deterministic blocks for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    uint32_t block_a[4] = {0U, 0U, 0U, 0U};
    uint32_t block_b[4] = {0U, 0U, 0U, 0U};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1101ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_philox_next4 first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1101ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_philox_next4 second create status");

    fb_rng_philox_next4(rng_a, block_a);
    fb_rng_philox_next4(rng_b, block_b);

    for (int i = 0; i < 4; ++i) {
        ASSERT_TRUE(block_a[i] == block_b[i], "fb_rng_philox_next4 same-seed block matches");
    }

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_philox_next4_advances_by_block(void) {
    TEST_CASE("fb_rng_philox_next4 advances by one Philox block per call");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    uint32_t second_block[4] = {0U, 0U, 0U, 0U};
    uint32_t skipped_block[4] = {0U, 0U, 0U, 0U};
    int differs = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 1102ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_philox_next4 advance first create status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 1102ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_philox_next4 advance second create status");

    fb_rng_philox_next4(rng_a, skipped_block);
    fb_rng_philox_next4(rng_a, second_block);

    ASSERT_EQ_INT((int)fb_rng_skip_ahead(rng_b, 1ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_philox_next4 skip status");
    fb_rng_philox_next4(rng_b, skipped_block);

    for (int i = 0; i < 4; ++i) {
        ASSERT_TRUE(second_block[i] == skipped_block[i], "fb_rng_philox_next4 skipped block matches second block");
        if (second_block[i] != 0U) {
            differs = 1;
        }
    }

    ASSERT_TRUE(differs, "fb_rng_philox_next4 returns nontrivial block data");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

int main(void) {
    TEST_SUITE("fb_rng_philox_next4_basic");
    test_fb_rng_philox_next4_deterministic_blocks();
    test_fb_rng_philox_next4_advances_by_block();
    print_test_summary("fb_rng_philox_next4_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
