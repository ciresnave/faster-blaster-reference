#define RNG_C_SUITE_NAME "fb_rng_c_poisson_basic"
#define RNG_C_LABEL "fb_rng_c_poisson"
#define RNG_C_CREATE_FN fb_rng_create_mt19937
#define RNG_C_MATCH_SEED 1391ULL
#define RNG_C_DETERMINISM_SEED 1392ULL
#define RNG_C_INVALID_SEED 1393ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cpoisson((STATE), (COUNT), (OUT), 4.0)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_poisson((STATE), (COUNT), (float _Complex)4.0F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) >= 0.0F, RNG_C_LABEL " real part is nonnegative"); \
        ASSERT_TRUE(fabsf(crealf(SAMPLE) - roundf(crealf(SAMPLE))) < 1e-4F, \
                    RNG_C_LABEL " real part is integer-like"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"