#define RNG_Z_SUITE_NAME "fb_rng_zgaussian_basic"
#define RNG_Z_LABEL "fb_rng_zgaussian"
#define RNG_Z_CREATE_FN fb_rng_create_philox
#define RNG_Z_MATCH_SEED 777ULL
#define RNG_Z_DETERMINISM_SEED 778ULL
#define RNG_Z_INVALID_SEED 779ULL
#define RNG_Z_SAMPLE_COUNT 6
#define RNG_Z_PUBLIC_CALL(STATE, COUNT, OUT) fb_rng_zgaussian((STATE), (COUNT), (OUT), 0.5, 1.0)
#define RNG_Z_INTERNAL_CALL(STATE, COUNT, OUT) \
    fb_rng_z_gaussian((STATE), (COUNT), (double _Complex)0.5, (double _Complex)1.0, (OUT))
#define RNG_Z_ASSERT_SAMPLE(SAMPLE) \
    do { \
        ASSERT_TRUE(isfinite(creal(SAMPLE)), RNG_Z_LABEL " real part is finite"); \
        ASSERT_TRUE(fabs(cimag(SAMPLE)) < 1e-12, RNG_Z_LABEL " imaginary part stays zero"); \
    } while (0)
#define RNG_Z_AFTER_SAMPLES(SAMPLES, COUNT) \
    do { \
        int varies = 0; \
        for (int i = 1; i < (COUNT); ++i) { \
            if (!ieee_equal_double(creal((SAMPLES)[i]), creal((SAMPLES)[0]), 0.0)) { \
                varies = 1; \
                break; \
            } \
        } \
        ASSERT_TRUE(varies, RNG_Z_LABEL " samples vary across draws"); \
    } while (0)

#include "rng_z_wrapper_direct_test_template.h"