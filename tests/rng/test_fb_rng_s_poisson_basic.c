#define RNG_S_SUITE_NAME "fb_rng_s_poisson_basic"
#define RNG_S_LABEL "fb_rng_s_poisson"
#define RNG_S_CREATE_FN fb_rng_create_mt19937
#define RNG_S_MATCH_SEED 101ULL
#define RNG_S_DETERMINISM_SEED 102ULL
#define RNG_S_INVALID_SEED 103ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_spoisson((STATE), (COUNT), (OUT), 4.0)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_poisson((STATE), (COUNT), 4.0F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= 0.0F, RNG_S_LABEL " sample is nonnegative"); \
        ASSERT_TRUE(fabsf((SAMPLE) - roundf(SAMPLE)) < 1e-4F, \
                    RNG_S_LABEL " sample is integer-like"); \
    } while (0)
#define RNG_S_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_s_poisson((STATE), 1, -1.0F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " negative-lambda status"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"