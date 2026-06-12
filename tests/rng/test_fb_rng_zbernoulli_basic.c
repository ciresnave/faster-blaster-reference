#define RNG_Z_SUITE_NAME "fb_rng_zbernoulli_basic"
#define RNG_Z_LABEL "fb_rng_zbernoulli"
#define RNG_Z_CREATE_FN fb_rng_create_mt19937
#define RNG_Z_MATCH_SEED 303ULL
#define RNG_Z_DETERMINISM_SEED 304ULL
#define RNG_Z_INVALID_SEED 305ULL
#define RNG_Z_SAMPLE_COUNT 8
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zbernoulli((STATE), (COUNT), (OUT), 0.25)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) \
    fb_rng_z_bernoulli((STATE), (COUNT), (double _Complex)0.25, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(creal(SAMPLE) == 0.0 || creal(SAMPLE) == 1.0, \
                    RNG_Z_LABEL " real part is binary"); \
        ASSERT_TRUE(fabs(cimag(SAMPLE)) < 1e-12, RNG_Z_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"