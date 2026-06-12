#define RNG_S_SUITE_NAME "fb_rng_sexponential_basic"
#define RNG_S_LABEL "fb_rng_sexponential"
#define RNG_S_CREATE_FN fb_rng_create_philox
#define RNG_S_MATCH_SEED 901ULL
#define RNG_S_DETERMINISM_SEED 902ULL
#define RNG_S_INVALID_SEED 903ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_sexponential((STATE), (COUNT), (OUT), 2.0F)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_exponential((STATE), (COUNT), 2.0F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0F, RNG_S_LABEL " sample is positive"); \
    } while (0)
#define RNG_S_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_s_exponential((STATE), 1, 0.0F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " zero-lambda status"); \
        ASSERT_EQ_INT((int)fb_rng_s_exponential((STATE), 1, -1.0F, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_S_LABEL " negative-lambda status"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"