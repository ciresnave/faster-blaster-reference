#define RNG_D_SUITE_NAME "fb_rng_dexponential_basic"
#define RNG_D_LABEL "fb_rng_dexponential"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 901ULL
#define RNG_D_DETERMINISM_SEED 902ULL
#define RNG_D_INVALID_SEED 903ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dexponential((STATE), (COUNT), (OUT), 2.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_exponential((STATE), (COUNT), 2.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0, RNG_D_LABEL " sample is positive"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_exponential((STATE), 1, 0.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " zero-lambda status"); \
        ASSERT_EQ_INT((int)fb_rng_d_exponential((STATE), 1, -1.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " negative-lambda status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"