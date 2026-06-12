#define RNG_C_SUITE_NAME "fb_rng_c_gaussian_basic"
#define RNG_C_LABEL "fb_rng_c_gaussian"
#define RNG_C_CREATE_FN fb_rng_create_philox
#define RNG_C_MATCH_SEED 1371ULL
#define RNG_C_DETERMINISM_SEED 1372ULL
#define RNG_C_INVALID_SEED 1373ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cgaussian((STATE), (COUNT), (OUT), 0.0F, 1.0F)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_gaussian((STATE), (COUNT), 0.0F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite((double)crealf(SAMPLE)), RNG_C_LABEL " real part is finite"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"