#define RNG_S_SUITE_NAME "fb_rng_s_binomial_basic"
#define RNG_S_LABEL "fb_rng_s_binomial"
#define RNG_S_CREATE_FN fb_rng_create_mt19937
#define RNG_S_MATCH_SEED 202ULL
#define RNG_S_DETERMINISM_SEED 203ULL
#define RNG_S_INVALID_SEED 204ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_sbinomial((STATE), (COUNT), (OUT), 10, 0.5)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_binomial((STATE), (COUNT), 10, 0.5F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= 0.0F && (SAMPLE) <= 10.0F, \
                    RNG_S_LABEL " sample stays within trial bounds"); \
        ASSERT_TRUE(fabsf((SAMPLE) - roundf(SAMPLE)) < 1e-4F, \
                    RNG_S_LABEL " sample is integer-like"); \
    } while (0)
#define RNG_S_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_s_binomial((STATE), 1, 10, -0.1F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " negative-probability status"); \
        ASSERT_EQ_INT((int)fb_rng_s_binomial((STATE), 1, 10, 1.1F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " probability-above-one status"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"