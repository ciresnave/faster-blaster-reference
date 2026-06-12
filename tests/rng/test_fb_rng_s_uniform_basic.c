#define RNG_S_SUITE_NAME "fb_rng_s_uniform_basic"
#define RNG_S_LABEL "fb_rng_s_uniform"
#define RNG_S_CREATE_FN fb_rng_create_philox
#define RNG_S_MATCH_SEED 41ULL
#define RNG_S_DETERMINISM_SEED 42ULL
#define RNG_S_INVALID_SEED 43ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_suniform((STATE), (COUNT), (OUT), -1.0F, 2.0F)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_uniform((STATE), (COUNT), -1.0F, 2.0F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE((SAMPLE) >= -1.0F && (SAMPLE) <= 2.0F, \
                    RNG_S_LABEL " sample stays in range"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"