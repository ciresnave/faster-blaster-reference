#define RNG_C_SUITE_NAME "fb_rng_c_lognormal_basic"
#define RNG_C_LABEL "fb_rng_c_lognormal"
#define RNG_C_CREATE_FN fb_rng_create_philox
#define RNG_C_MATCH_SEED 1381ULL
#define RNG_C_DETERMINISM_SEED 1382ULL
#define RNG_C_INVALID_SEED 1383ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_clognormal((STATE), (COUNT), (OUT), 0.2F, 0.5F)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_lognormal((STATE), (COUNT), (float _Complex)0.2F, (float _Complex)0.5F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) > 0.0F, RNG_C_LABEL " real part is positive"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"