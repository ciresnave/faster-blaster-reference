#define RNG_C_SUITE_NAME "fb_rng_c_gamma_dist_basic"
#define RNG_C_LABEL "fb_rng_c_gamma_dist"
#define RNG_C_CREATE_FN fb_rng_create_philox
#define RNG_C_MATCH_SEED 1361ULL
#define RNG_C_DETERMINISM_SEED 1362ULL
#define RNG_C_INVALID_SEED 1363ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cgamma_dist((STATE), (COUNT), (OUT), 2.0F, 1.0F)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_gamma_dist((STATE), (COUNT), (float _Complex)2.0F, (float _Complex)1.0F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) > 0.0F, RNG_C_LABEL " real part is positive"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"