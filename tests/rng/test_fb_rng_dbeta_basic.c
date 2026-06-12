#define RNG_D_SUITE_NAME "fb_rng_dbeta_basic"
#define RNG_D_LABEL "fb_rng_dbeta"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 501ULL
#define RNG_D_DETERMINISM_SEED 502ULL
#define RNG_D_INVALID_SEED 503ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dbeta((STATE), (COUNT), (OUT), 2.0, 3.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_beta((STATE), (COUNT), 2.0, 3.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0 && (SAMPLE) < 1.0, \
                    RNG_D_LABEL " sample stays inside (0,1)"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_beta((STATE), 1, 0.0, 3.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " nonpositive-alpha status"); \
        ASSERT_EQ_INT((int)fb_rng_d_beta((STATE), 1, 2.0, 0.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " nonpositive-beta status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"