/*
 * test_fb_rng_state_basic.c — RNG state create/seed/destroy
 */
#include "fb_rng.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_rng_state tests ===\n");

    fb_rng_state_t *rng = NULL;
    fb_status_t st;

    /* Create Philox RNG */
    st = fb_rng_create_philox(&rng, 12345ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_create_philox SUCCESS");
    ASSERT_TRUE(rng != NULL, "philox state non-NULL");
    fb_rng_destroy(rng);
    rng = NULL;

    /* Create MT19937 RNG */
    st = fb_rng_create_mt19937(&rng, 42ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_create_mt19937 SUCCESS");
    ASSERT_TRUE(rng != NULL, "mt19937 state non-NULL");
    fb_rng_destroy(rng);
    rng = NULL;

    /* Create PCG64 RNG */
    st = fb_rng_create_pcg(&rng, 99ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_create_pcg SUCCESS");
    ASSERT_TRUE(rng != NULL, "pcg state non-NULL");
    fb_rng_destroy(rng);
    rng = NULL;

    /* Create with generic fb_rng_create */
    st = fb_rng_create(&rng, FB_RNG_PHILOX4X32_10, 1ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_create SUCCESS");
    ASSERT_TRUE(rng != NULL, "generic state non-NULL");

    /* Re-seeding should succeed */
    st = fb_rng_set_seed(rng, 0ULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_rng_set_seed returns SUCCESS");

    /* State size for this type should be > 0 */
    size_t sz = fb_rng_get_state_size(FB_RNG_PHILOX4X32_10);
    ASSERT_TRUE(sz > 0, "state size > 0");

    fb_rng_destroy(rng);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
