#define RNG_D_SUITE_NAME "fb_rng_d_uniform_basic"
#define RNG_D_LABEL "fb_rng_d_uniform"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 41ULL
#define RNG_D_DETERMINISM_SEED 42ULL
#define RNG_D_INVALID_SEED 43ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_duniform((STATE), (COUNT), (OUT), -1.0, 2.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_uniform((STATE), (COUNT), -1.0, 2.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= -1.0 && (SAMPLE) <= 2.0, \
                    RNG_D_LABEL " sample stays in range"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"