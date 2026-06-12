#define RNG_C_SUITE_NAME "fb_rng_c_exponential_basic"
#define RNG_C_LABEL "fb_rng_c_exponential"
#define RNG_C_CREATE_FN fb_rng_create_philox
#define RNG_C_MATCH_SEED 1341ULL
#define RNG_C_DETERMINISM_SEED 1342ULL
#define RNG_C_INVALID_SEED 1343ULL
#define RNG_C_SAMPLE_COUNT 6
#define RNG_C_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_cexponential((STATE), (COUNT), (OUT), 2.0F)
#define RNG_C_INTERNAL_CALL(STATE, COUNT, OUT) fb_rng_c_exponential((STATE), (COUNT), (float _Complex)2.0F, (OUT))
#define RNG_C_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(crealf(SAMPLE) > 0.0F, RNG_C_LABEL " real part is positive"); \
        ASSERT_EQ_FLT(cimagf(SAMPLE), 0.0F, 1e-6F, RNG_C_LABEL " imaginary part stays zero"); \
    } while (0)

#include "rng_c_wrapper_direct_test_template.h"