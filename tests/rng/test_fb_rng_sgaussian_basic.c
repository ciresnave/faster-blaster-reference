#define RNG_S_SUITE_NAME "fb_rng_sgaussian_basic"
#define RNG_S_LABEL "fb_rng_sgaussian"
#define RNG_S_CREATE_FN fb_rng_create_philox
#define RNG_S_MATCH_SEED 701ULL
#define RNG_S_DETERMINISM_SEED 702ULL
#define RNG_S_INVALID_SEED 703ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_sgaussian((STATE), (COUNT), (OUT), 0.0F, 1.0F)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_gaussian((STATE), (COUNT), 0.0F, 1.0F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite((double)(SAMPLE)), RNG_S_LABEL " sample is finite"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"