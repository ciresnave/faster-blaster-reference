#define RNG_D_SUITE_NAME "fb_rng_dbinomial_basic"
#define RNG_D_LABEL "fb_rng_dbinomial"
#define RNG_D_CREATE_FN fb_rng_create_mt19937
#define RNG_D_MATCH_SEED 202ULL
#define RNG_D_DETERMINISM_SEED 203ULL
#define RNG_D_INVALID_SEED 204ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dbinomial((STATE), (COUNT), (OUT), 12, 0.6)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_binomial((STATE), (COUNT), 12, 0.6, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= 0.0 && (SAMPLE) <= 12.0, \
                    RNG_D_LABEL " sample stays within trial bounds"); \
        ASSERT_TRUE(fabs((SAMPLE) - round(SAMPLE)) < 1e-12, \
                    RNG_D_LABEL " sample is integer-like"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_binomial((STATE), 1, 12, -0.1, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " negative-probability status"); \
        ASSERT_EQ_INT((int)fb_rng_d_binomial((STATE), 1, 12, 1.1, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " probability-above-one status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"