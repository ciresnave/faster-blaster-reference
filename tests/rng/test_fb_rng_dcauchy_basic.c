#define RNG_D_SUITE_NAME "fb_rng_dcauchy_basic"
#define RNG_D_LABEL "fb_rng_dcauchy"
#define RNG_D_CREATE_FN fb_rng_create_philox
#define RNG_D_MATCH_SEED 801ULL
#define RNG_D_DETERMINISM_SEED 802ULL
#define RNG_D_INVALID_SEED 803ULL
#define RNG_D_SAMPLE_COUNT 6
#define RNG_D_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_dcauchy((STATE), (COUNT), (OUT), 0.0, 1.0)
#define RNG_D_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_d_cauchy((STATE), (COUNT), 0.0, 1.0, (OUT))
#define RNG_D_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite(SAMPLE), RNG_D_LABEL " sample is finite"); \
    } while (0)

#include "rng_d_wrapper_direct_test_template.h"