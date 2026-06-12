#define RNG_D_SUITE_NAME "fb_rng_dgamma_dist_basic"
#define RNG_D_LABEL "fb_rng_dgamma_dist"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 601ULL
#define RNG_D_DETERMINISM_SEED 602ULL
#define RNG_D_INVALID_SEED 603ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dgamma_dist((STATE), (COUNT), (OUT), 2.0, 1.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_gamma_dist((STATE), (COUNT), 2.0, 1.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0, RNG_D_LABEL " sample is positive"); \
    } while (0)
#define RNG_D_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do { \
        ASSERT_EQ_INT((int)fb_rng_d_gamma_dist((STATE), 1, 0.0, 1.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " nonpositive-shape status"); \
        ASSERT_EQ_INT((int)fb_rng_d_gamma_dist((STATE), 1, 2.0, 0.0, (OUTPUT)), \
                      (int)FB_STATUS_INVALID_ARG, \
                      RNG_D_LABEL " nonpositive-scale status"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"