#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_next_float_deterministic_sequence(void) {
    TEST_CASE("fb_rng_next_float produces deterministic sequences in [0,1)");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float seq_a[8] = {0.0F};
    float seq_b[8] = {0.0F};
    int varies = 0;

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 901ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_float first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 901ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_float second create status");

    for (int i = 0; i < 8; ++i) {
        seq_a[i] = fb_rng_next_float(rng_a);
        seq_b[i] = fb_rng_next_float(rng_b);
        ASSERT_EQ_FLT(seq_a[i], seq_b[i], 1e-7F, "fb_rng_next_float same-seed draw matches");
        ASSERT_TRUE(seq_a[i] >= 0.0F, "fb_rng_next_float draw is nonnegative");
        ASSERT_TRUE(seq_a[i] < 1.0F, "fb_rng_next_float draw is less than one");
        if (i > 0 && seq_a[i] != seq_a[0])
            varies = 1;
    }

    ASSERT_TRUE(varies, "fb_rng_next_float advances the generator state");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_next_float_reseed_restores_sequence(void) {
    TEST_CASE("fb_rng_next_float sequence is restored by reseeding");

    fb_rng_state_t *rng = NULL;
    float baseline[4] = {0.0F};
    float replay[4] = {0.0F};

    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng, 902ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_float reseed create status");

    for (int i = 0; i < 4; ++i) {
        baseline[i] = fb_rng_next_float(rng);
    }

    ASSERT_EQ_INT((int)fb_rng_set_seed(rng, 902ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_float reseed status");

    for (int i = 0; i < 4; ++i) {
        replay[i] = fb_rng_next_float(rng);
        ASSERT_EQ_FLT(baseline[i], replay[i], 1e-7F, "fb_rng_next_float reseed restores draw");
    }

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_next_float_basic");
    test_fb_rng_next_float_deterministic_sequence();
    test_fb_rng_next_float_reseed_restores_sequence();
    print_test_summary("fb_rng_next_float_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
