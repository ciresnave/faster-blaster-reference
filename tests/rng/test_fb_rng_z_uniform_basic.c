#define RNG_Z_SUITE_NAME "fb_rng_z_uniform_basic"
#define RNG_Z_LABEL "fb_rng_z_uniform"
#define RNG_Z_CREATE_FN fb_rng_create_philox
#define RNG_Z_MATCH_SEED 1401ULL
#define RNG_Z_DETERMINISM_SEED 1402ULL
#define RNG_Z_INVALID_SEED 1403ULL
#define RNG_Z_SAMPLE_COUNT 6
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zuniform((STATE), (COUNT), (OUT), 0.25, 1.25)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_z_uniform((STATE), (COUNT), (double _Complex)0.25, (double _Complex)1.25, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(creal(SAMPLE) >= 0.25 && creal(SAMPLE) <= 1.25, \
                    RNG_Z_LABEL " real part stays in the current implementation range"); \
        ASSERT_TRUE(cimag(SAMPLE) >= 0.0 && cimag(SAMPLE) <= 1.0, \
                    RNG_Z_LABEL " imaginary part stays in the current implementation range"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"