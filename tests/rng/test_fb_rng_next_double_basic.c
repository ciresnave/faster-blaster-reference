#include "fb_rng.h"
#include "test_common.h"

static void test_fb_rng_next_double_deterministic_sequence(void) {
    TEST_CASE("fb_rng_next_double produces deterministic sequences in [0,1)");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    double seq_a[8] = {0.0};
    double seq_b[8] = {0.0};
    int varies = 0;

    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_a, 1001ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_double first create status");
    ASSERT_EQ_INT((int)fb_rng_create_mt19937(&rng_b, 1001ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_double second create status");

    for (int i = 0; i < 8; ++i) {
        seq_a[i] = fb_rng_next_double(rng_a);
        seq_b[i] = fb_rng_next_double(rng_b);
        ASSERT_EQ_DBL(seq_a[i], seq_b[i], 1e-12, "fb_rng_next_double same-seed draw matches");
        ASSERT_TRUE(seq_a[i] >= 0.0, "fb_rng_next_double draw is nonnegative");
        ASSERT_TRUE(seq_a[i] < 1.0, "fb_rng_next_double draw is less than one");
        if (i > 0 && seq_a[i] != seq_a[0])
            varies = 1;
    }

    ASSERT_TRUE(varies, "fb_rng_next_double advances the generator state");

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_fb_rng_next_double_reseed_restores_sequence(void) {
    TEST_CASE("fb_rng_next_double sequence is restored by reseeding");

    fb_rng_state_t *rng = NULL;
    double baseline[4] = {0.0};
    double replay[4] = {0.0};

    ASSERT_EQ_INT((int)fb_rng_create_pcg(&rng, 1002ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_double reseed create status");

    for (int i = 0; i < 4; ++i) {
        baseline[i] = fb_rng_next_double(rng);
    }

    ASSERT_EQ_INT((int)fb_rng_set_seed(rng, 1002ULL), (int)FB_STATUS_SUCCESS,
                  "fb_rng_next_double reseed status");

    for (int i = 0; i < 4; ++i) {
        replay[i] = fb_rng_next_double(rng);
        ASSERT_EQ_DBL(baseline[i], replay[i], 1e-12, "fb_rng_next_double reseed restores draw");
    }

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE("fb_rng_next_double_basic");
    test_fb_rng_next_double_deterministic_sequence();
    test_fb_rng_next_double_reseed_restores_sequence();
    print_test_summary("fb_rng_next_double_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
