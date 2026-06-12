#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_create_philox_same_seed_same_block(void) {
    TEST_CASE("fb_rng_create_philox produces the same first Philox block for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    uint32_t block_a[4] = {0U, 0U, 0U, 0U};
    uint32_t block_b[4] = {0U, 0U, 0U, 0U};

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 55ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_philox first status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 55ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_philox second status");
    ASSERT_TRUE(rng_a != NULL, "fb_rng_create_philox first state non-null");
    ASSERT_TRUE(rng_b != NULL, "fb_rng_create_philox second state non-null");

    fb_rng_philox_next4(rng_a, block_a);
    fb_rng_philox_next4(rng_b, block_b);
    for (int i = 0; i < 4; ++i)
        ASSERT_EQ_INT((int)block_a[i], (int)block_b[i], "fb_rng_create_philox same-seed word matches");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_create_philox_different_seed_changes_block(void) {
    TEST_CASE("fb_rng_create_philox changes the first block when the seed changes");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    uint32_t block_a[4] = {0U, 0U, 0U, 0U};
    uint32_t block_b[4] = {0U, 0U, 0U, 0U};
    int differs = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_a, 55ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_philox same-seed baseline status");
    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng_b, 56ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_philox different-seed status");

    fb_rng_philox_next4(rng_a, block_a);
    fb_rng_philox_next4(rng_b, block_b);
    for (int i = 0; i < 4; ++i) {
        if (block_a[i] != block_b[i]) {
            differs = 1;
            break;
        }
    }
    ASSERT_TRUE(differs, "fb_rng_create_philox different seed changes output block");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

int main(void) {
    TEST_SUITE("fb_rng_create_philox_basic");
    test_fb_rng_create_philox_same_seed_same_block();
    test_fb_rng_create_philox_different_seed_changes_block();
    print_test_summary("fb_rng_create_philox_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
