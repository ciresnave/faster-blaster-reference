#define RNG_S_SUITE_NAME "fb_rng_s_bernoulli_basic"
#define RNG_S_LABEL "fb_rng_s_bernoulli"
#define RNG_S_CREATE_FN fb_rng_create_mt19937
#define RNG_S_MATCH_SEED 303ULL
#define RNG_S_DETERMINISM_SEED 304ULL
#define RNG_S_INVALID_SEED 305ULL
#define RNG_S_SAMPLE_COUNT 8
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_sbernoulli((STATE), (COUNT), (OUT), 0.25)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_bernoulli((STATE), (COUNT), 0.25F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) == 0.0F || (SAMPLE) == 1.0F, \
                    RNG_S_LABEL " sample is binary"); \
    } while (0)
#define RNG_S_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_s_bernoulli((STATE), 1, -0.1F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " negative-probability status"); \
        ASSERT_EQ_INT((int)fb_rng_s_bernoulli((STATE), 1, 1.1F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " probability-above-one status"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"