#define RNG_S_SUITE_NAME "fb_rng_s_gaussian_basic"
#define RNG_S_LABEL "fb_rng_s_gaussian"
#define RNG_S_CREATE_FN fb_rng_create_philox
#define RNG_S_MATCH_SEED 777ULL
#define RNG_S_DETERMINISM_SEED 778ULL
#define RNG_S_INVALID_SEED 779ULL
#define RNG_S_SAMPLE_COUNT 6
#define RNG_S_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_sgaussian((STATE), (COUNT), (OUT), 0.5F, 1.0F)
#define RNG_S_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_s_gaussian((STATE), (COUNT), 0.5F, 1.0F, (OUT))
#define RNG_S_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite(SAMPLE), RNG_S_LABEL " sample stays finite"); \
    } while (0)
#define RNG_S_AFTER_SAMPLES(SAMPLES, COUNT) \
    do { \
        int varies = 0; \
        for (int i = 1; i < (COUNT); ++i) { \
            if (!ieee_equal_float((SAMPLES)[i], (SAMPLES)[0], 0.0F)) { \
                varies = 1; \
                break; \
            } \
        } \
        ASSERT_TRUE(varies, RNG_S_LABEL " samples vary across draws"); \
    } while (0)

#include "rng_s_wrapper_direct_test_template.h"