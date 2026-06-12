#define RNG_C_SUITE_NAME "fb_rng_c_bernoulli_basic"
#define RNG_C_LABEL "fb_rng_c_bernoulli"
#define RNG_C_CREATE_FN fb_rng_create_mt19937
#define RNG_C_MATCH_SEED 1301ULL
#define RNG_C_DETERMINISM_SEED 1302ULL
#define RNG_C_INVALID_SEED 1303ULL
#define RNG_C_SAMPLE_COUNT 8
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cbernoulli((STATE), (COUNT), (OUT), 0.25)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_bernoulli((STATE), (COUNT), (float _Complex)0.25F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) == 0.0F || crealf(SAMPLE) == 1.0F, \
                    RNG_C_LABEL " real part is binary"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"