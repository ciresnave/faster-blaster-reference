#define RNG_Z_SUITE_NAME "fb_rng_zpoisson_basic"
#define RNG_Z_LABEL "fb_rng_zpoisson"
#define RNG_Z_CREATE_FN fb_rng_create_mt19937
#define RNG_Z_MATCH_SEED 101ULL
#define RNG_Z_DETERMINISM_SEED 102ULL
#define RNG_Z_INVALID_SEED 103ULL
#define RNG_Z_SAMPLE_COUNT 6
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zpoisson((STATE), (COUNT), (OUT), 4.0)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) \
    fb_rng_z_poisson((STATE), (COUNT), (double _Complex)4.0, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(creal(SAMPLE) >= 0.0, RNG_Z_LABEL " real part is nonnegative"); \
        ASSERT_TRUE(fabs(creal(SAMPLE) - round(creal(SAMPLE))) < 1e-12, \
                    RNG_Z_LABEL " real part is integer-like"); \
        ASSERT_TRUE(fabs(cimag(SAMPLE)) < 1e-12, RNG_Z_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"