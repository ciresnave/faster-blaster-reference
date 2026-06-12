#define RNG_S_SUITE_NAME "fb_rng_slognormal_basic"
#define RNG_S_LABEL "fb_rng_slognormal"
#define RNG_S_CREATE_FN fb_rng_create_philox
#define RNG_S_MATCH_SEED 1001ULL
#define RNG_S_DETERMINISM_SEED 1002ULL
#define RNG_S_INVALID_SEED 1003ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_slognormal((STATE), (COUNT), (OUT), 0.2F, 0.5F)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_lognormal((STATE), (COUNT), 0.2F, 0.5F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) > 0.0F, RNG_S_LABEL " sample is positive"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"