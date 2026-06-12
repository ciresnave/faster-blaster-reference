#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_get_state_size_returns_positive_size_for_known_types(void) {
    TEST_CASE("fb_rng_get_state_size returns a positive size for all known generator types");

    size_t philox = fb_rng_get_state_size(FB_RNG_PHILOX4X32_10);
    size_t mt19937 = fb_rng_get_state_size(FB_RNG_MT19937);
    size_t pcg = fb_rng_get_state_size(FB_RNG_PCG64);

    ASSERT_TRUE(philox > 0U, "fb_rng_get_state_size philox size is positive");
    ASSERT_TRUE(mt19937 > 0U, "fb_rng_get_state_size mt19937 size is positive");
    ASSERT_TRUE(pcg > 0U, "fb_rng_get_state_size pcg size is positive");
    ASSERT_TRUE(philox == mt19937,
                "fb_rng_get_state_size current implementation keeps philox and mt19937 sizes equal");
    ASSERT_TRUE(philox == pcg,
                "fb_rng_get_state_size current implementation keeps philox and pcg sizes equal");
}

static void test_fb_rng_get_state_size_currently_ignores_unknown_enums(void) {
    TEST_CASE("fb_rng_get_state_size currently ignores unknown enum values and returns the implementation size");

    size_t known = fb_rng_get_state_size(FB_RNG_PHILOX4X32_10);
    size_t invalid_negative = fb_rng_get_state_size((fb_rng_type_t)-1);
    size_t invalid_large = fb_rng_get_state_size((fb_rng_type_t)99);

    ASSERT_TRUE(invalid_negative == known,
                "fb_rng_get_state_size negative invalid enum matches known size");
    ASSERT_TRUE(invalid_large == known,
                "fb_rng_get_state_size large invalid enum matches known size");
}

int main(void) {
    TEST_SUITE("fb_rng_get_state_size_basic");
    test_fb_rng_get_state_size_returns_positive_size_for_known_types();
    test_fb_rng_get_state_size_currently_ignores_unknown_enums();
    print_test_summary("fb_rng_get_state_size_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}