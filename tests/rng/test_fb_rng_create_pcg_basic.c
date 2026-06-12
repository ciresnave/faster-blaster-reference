#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_create_pcg_same_seed_same_sequence(void) {
    TEST_CASE("fb_rng_create_pcg produces the same sequence for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;

    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng_a, 77ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_pcg first status");
    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng_b, 77ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_pcg second status");
    ASSERT_TRUE(rng_a != NULL, "fb_rng_create_pcg first state non-null");
    ASSERT_TRUE(rng_b != NULL, "fb_rng_create_pcg second state non-null");

    for (int i = 0; i < 4; ++i)
        ASSERT_EQ_FLT(fb_rng_next_float(rng_a), fb_rng_next_float(rng_b), 1e-7F,
                      "fb_rng_create_pcg same-seed sample matches");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_create_pcg_different_seed_changes_sequence(void) {
    TEST_CASE("fb_rng_create_pcg changes the generated sequence when the seed changes");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    int differs = 0;

    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng_a, 77ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_pcg baseline status");
    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng_b, 78ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_create_pcg different-seed status");

    for (int i = 0; i < 4; ++i) {
        float a = fb_rng_next_float(rng_a);
        float b = fb_rng_next_float(rng_b);
        if (a != b) {
            differs = 1;
            break;
        }
    }
    ASSERT_TRUE(differs, "fb_rng_create_pcg different seed changes output");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

int main(void) {
    TEST_SUITE("fb_rng_create_pcg_basic");
    test_fb_rng_create_pcg_same_seed_same_sequence();
    test_fb_rng_create_pcg_different_seed_changes_sequence();
    print_test_summary("fb_rng_create_pcg_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
