#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_create_matches_direct_mt19937_create(void) {
    TEST_CASE("fb_rng_create with MT19937 matches the direct MT19937 constructor");

    fb_rng_state_t *generic = NULL;
    fb_rng_state_t *direct = NULL;

    ASSERT_EQ_INT((int)fb_rng_create(&generic, FB_RNG_MT19937, 321ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create generic MT19937 status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&direct, 321ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create direct MT19937 status");
    ASSERT_TRUE(generic != NULL, "fb_rng_create generic state non-null");
    ASSERT_TRUE(direct != NULL, "fb_rng_create direct state non-null");

    for (int i = 0; i < 4; ++i) {
        ASSERT_EQ_FLT(fb_rng_next_float(generic), fb_rng_next_float(direct), 1e-7F,
                      "fb_rng_create generic sequence matches direct MT19937");
    }

    fb_rng_destroy(generic);
    fb_rng_destroy(direct);
}

static void test_fb_rng_create_unsupported_type(void) {
    TEST_CASE("fb_rng_create returns not-supported for unknown generator types");

    fb_rng_state_t *rng = NULL;

    ASSERT_EQ_INT((int)fb_rng_create(&rng, (fb_rng_type_t)999, 0ULL), (int)FB_STATUS_NOT_SUPPORTED,
                  "fb_rng_create unsupported type status");
    ASSERT_TRUE(rng == NULL, "fb_rng_create unsupported type leaves state null");
}

int main(void) {
    TEST_SUITE("fb_rng_create_basic");
    test_fb_rng_create_matches_direct_mt19937_create();
    test_fb_rng_create_unsupported_type();
    print_test_summary("fb_rng_create_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
