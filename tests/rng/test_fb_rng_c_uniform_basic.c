#define RNG_C_SUITE_NAME "fb_rng_c_uniform_basic"
#define RNG_C_LABEL "fb_rng_c_uniform"
#define RNG_C_CREATE_FN fb_rng_create_philox
#define RNG_C_MATCH_SEED 1401ULL
#define RNG_C_DETERMINISM_SEED 1402ULL
#define RNG_C_INVALID_SEED 1403ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cuniform((STATE), (COUNT), (OUT), 0.25F, 1.25F)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_uniform((STATE), (COUNT), (float _Complex)0.25F, (float _Complex)1.25F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) >= 0.25F && crealf(SAMPLE) <= 1.25F, \
                    RNG_C_LABEL " real part stays in the current implementation range"); \
        ASSERT_TRUE(cimagf(SAMPLE) >= 0.0F && cimagf(SAMPLE) <= 1.0F, \
                    RNG_C_LABEL " imaginary part stays in the current implementation range"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"