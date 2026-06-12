#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_set_seed_restores_mt19937_sequence(void) {
    TEST_CASE("fb_rng_set_seed restores the MT19937 sequence for the same seed");

    fb_rng_state_t *rng = NULL;
    float baseline[3] = {0.0F, 0.0F, 0.0F};
    float replay[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng, 91ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_set_seed create MT19937 state");
    for (int i = 0; i < 3; ++i) {
        baseline[i] = fb_rng_next_float(rng);
    }

    ASSERT_EQ_INT((int)fb_rng_set_seed(rng, 91ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_set_seed reset MT19937 status");
    for (int i = 0; i < 3; ++i) {
        replay[i] = fb_rng_next_float(rng);
        ASSERT_EQ_FLT(replay[i], baseline[i], 1e-7F, "fb_rng_set_seed restored MT19937 sample");
    }

    fb_rng_destroy(rng);
}

static void test_fb_rng_set_seed_switches_and_restores_philox_stream(void) {
    TEST_CASE("fb_rng_set_seed switches and restores the Philox stream deterministically");

    fb_rng_state_t *rng = NULL;
    uint32_t baseline[4] = {0U, 0U, 0U, 0U};
    uint32_t changed[4] = {0U, 0U, 0U, 0U};
    uint32_t restored[4] = {0U, 0U, 0U, 0U};
    int differs = 0;

    ASSERT_EQ_INT((int)fb_rng_create_philox(&rng, 12ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_set_seed create Philox state");
    fb_rng_philox_next4(rng, baseline);

    ASSERT_EQ_INT((int)fb_rng_set_seed(rng, 13ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_set_seed change Philox seed status");
    fb_rng_philox_next4(rng, changed);
    for (int i = 0; i < 4; ++i) {
        if (baseline[i] != changed[i]) {
            differs = 1;
            break;
        }
    }
    ASSERT_TRUE(differs, "fb_rng_set_seed different Philox seed changes output block");

    ASSERT_EQ_INT((int)fb_rng_set_seed(rng, 12ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_set_seed restore Philox seed status");
    fb_rng_philox_next4(rng, restored);
    for (int i = 0; i < 4; ++i) {
        ASSERT_EQ_INT((int)restored[i], (int)baseline[i], "fb_rng_set_seed restored Philox block");
    }

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_set_seed_basic");
    test_fb_rng_set_seed_restores_mt19937_sequence();
    test_fb_rng_set_seed_switches_and_restores_philox_stream();
    print_test_summary("fb_rng_set_seed_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
