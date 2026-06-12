#define RNG_D_SUITE_NAME "fb_rng_d_poisson_basic"
#define RNG_D_LABEL "fb_rng_d_poisson"
#define RNG_D_CREATE_FN fb_rng_create_mt19937
#define RNG_D_MATCH_SEED 101ULL
#define RNG_D_DETERMINISM_SEED 102ULL
#define RNG_D_INVALID_SEED 103ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dpoisson((STATE), (COUNT), (OUT), 4.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_poisson((STATE), (COUNT), 4.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= 0.0, RNG_D_LABEL " sample is nonnegative"); \
        ASSERT_TRUE(fabs((SAMPLE) - round(SAMPLE)) < 1e-12, \
                    RNG_D_LABEL " sample is integer-like"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_poisson((STATE), 1, -1.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " negative-lambda status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"