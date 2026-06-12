#define RNG_Z_SUITE_NAME "fb_rng_z_cauchy_basic"
#define RNG_Z_LABEL "fb_rng_z_cauchy"
#define RNG_Z_CREATE_FN fb_rng_create_philox
#define RNG_Z_MATCH_SEED 801ULL
#define RNG_Z_DETERMINISM_SEED 802ULL
#define RNG_Z_INVALID_SEED 803ULL
#define RNG_Z_SAMPLE_COUNT 6
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zcauchy((STATE), (COUNT), (OUT), 0.0, 1.0)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_z_cauchy((STATE), (COUNT), 0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite(creal(SAMPLE)), RNG_Z_LABEL " real part is finite"); \
        ASSERT_TRUE(fabs(cimag(SAMPLE)) < 1e-12, RNG_Z_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"