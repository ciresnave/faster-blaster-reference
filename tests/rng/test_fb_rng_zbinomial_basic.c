#define RNG_Z_SUITE_NAME "fb_rng_zbinomial_basic"
#define RNG_Z_LABEL "fb_rng_zbinomial"
#define RNG_Z_CREATE_FN fb_rng_create_mt19937
#define RNG_Z_MATCH_SEED 202ULL
#define RNG_Z_DETERMINISM_SEED 203ULL
#define RNG_Z_INVALID_SEED 204ULL
#define RNG_Z_SAMPLE_COUNT 6
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zbinomial((STATE), (COUNT), (OUT), 10, 0.5)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) \
    fb_rng_z_binomial((STATE), (COUNT), 10, (double _Complex)0.5, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(creal(SAMPLE) >= 0.0 && creal(SAMPLE) <= 10.0, \
                    RNG_Z_LABEL " real part stays within trial bounds"); \
        ASSERT_TRUE(fabs(creal(SAMPLE) - round(creal(SAMPLE))) < 1e-12, \
                    RNG_Z_LABEL " real part is integer-like"); \
        ASSERT_TRUE(fabs(cimag(SAMPLE)) < 1e-12, RNG_Z_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"