#define RNG_D_SUITE_NAME "fb_rng_dlognormal_basic"
#define RNG_D_LABEL "fb_rng_dlognormal"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 1001ULL
#define RNG_D_DETERMINISM_SEED 1002ULL
#define RNG_D_INVALID_SEED 1003ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dlognormal((STATE), (COUNT), (OUT), 0.2, 0.5)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_lognormal((STATE), (COUNT), 0.2, 0.5, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0, RNG_D_LABEL " sample is positive"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"