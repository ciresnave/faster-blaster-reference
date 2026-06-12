#define RNG_D_SUITE_NAME "fb_rng_dbernoulli_basic"
#define RNG_D_LABEL "fb_rng_dbernoulli"
#define RNG_D_CREATE_FN fb_rng_create_mt19937
#define RNG_D_MATCH_SEED 303ULL
#define RNG_D_DETERMINISM_SEED 304ULL
#define RNG_D_INVALID_SEED 305ULL
#define RNG_D_SAMPLE_COUNT 8
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dbernoulli((STATE), (COUNT), (OUT), 0.25)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_bernoulli((STATE), (COUNT), 0.25, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) == 0.0 || (SAMPLE) == 1.0, \
                    RNG_D_LABEL " sample is binary"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_bernoulli((STATE), 1, -0.1, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " negative-probability status"); \
        ASSERT_EQ_INT((int)fb_rng_d_bernoulli((STATE), 1, 1.1, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " probability-above-one status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"