#ifndef RNG_C_WRAPPER_DIRECT_TEST_TEMPLATE_H
#define RNG_C_WRAPPER_DIRECT_TEST_TEMPLATE_H

#include "fb_rng.h"
#include "test_common.h"
#include "rng_complex_float_wrapper_test_helpers.h"

#include <math.h>

#ifndef RNG_C_SUITE_NAME
#error "RNG_C_SUITE_NAME must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_LABEL
#error "RNG_C_LABEL must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_CREATE_FN
#error "RNG_C_CREATE_FN must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_MATCH_SEED
#error "RNG_C_MATCH_SEED must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_DETERMINISM_SEED
#define RNG_C_DETERMINISM_SEED RNG_C_MATCH_SEED
#endif

#ifndef RNG_C_INVALID_SEED
#define RNG_C_INVALID_SEED (RNG_C_MATCH_SEED + 1ULL)
#endif

#ifndef RNG_C_SAMPLE_COUNT
#define RNG_C_SAMPLE_COUNT 6
#endif

#ifndef RNG_C_COMPARE_TOL
#define RNG_C_COMPARE_TOL 1e-6F
#endif

#ifndef RNG_C_PUBLIC_CALL
#error "RNG_C_PUBLIC_CALL must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_INTERNAL_CALL
#error "RNG_C_INTERNAL_CALL must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_ASSERT_SAMPLE
#error "RNG_C_ASSERT_SAMPLE must be defined before including rng_c_wrapper_direct_test_template.h"
#endif

#ifndef RNG_C_AFTER_SAMPLES
#define RNG_C_AFTER_SAMPLES(SAMPLES, COUNT) \
    do {                                     \
        (void)(SAMPLES);                     \
        (void)(COUNT);                       \
    } while (0)
#endif

#ifndef RNG_C_EXTRA_INVALID_ASSERTS
#define RNG_C_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do {                                           \
        (void)(STATE);                             \
        (void)(OUTPUT);                            \
    } while (0)
#endif

static void test_rng_c_exact_stem_matches_public_wrapper(void) {
    TEST_CASE(RNG_C_LABEL " exact stem matches the public wrapper for the same seed");

    fb_rng_state_t *rng_public = NULL;
    fb_rng_state_t *rng_internal = NULL;
    float _Complex public_out[RNG_C_SAMPLE_COUNT] = {0};
    float _Complex internal_out[RNG_C_SAMPLE_COUNT] = {0};

    ASSERT_EQ_INT((int)RNG_C_CREATE_FN(&rng_public, RNG_C_MATCH_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " public create status");
    ASSERT_EQ_INT((int)RNG_C_CREATE_FN(&rng_internal, RNG_C_MATCH_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " internal create status");

    ASSERT_EQ_INT((int)RNG_C_PUBLIC_CALL(rng_public, RNG_C_SAMPLE_COUNT, public_out),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " public call status");
    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(rng_internal, RNG_C_SAMPLE_COUNT, internal_out),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " internal call status");

    fb_rng_test_assert_complex_float_arrays_match(
        public_out, internal_out, RNG_C_SAMPLE_COUNT, RNG_C_COMPARE_TOL,
        RNG_C_LABEL " wrapper real output matches exact stem output",
        RNG_C_LABEL " wrapper imaginary output matches exact stem output");

    fb_rng_destroy(rng_public);
    fb_rng_destroy(rng_internal);
}

static void test_rng_c_exact_stem_is_deterministic(void) {
    TEST_CASE(RNG_C_LABEL " exact stem produces deterministic samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float _Complex out_a[RNG_C_SAMPLE_COUNT] = {0};
    float _Complex out_b[RNG_C_SAMPLE_COUNT] = {0};

    ASSERT_EQ_INT((int)RNG_C_CREATE_FN(&rng_a, RNG_C_DETERMINISM_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " first create status");
    ASSERT_EQ_INT((int)RNG_C_CREATE_FN(&rng_b, RNG_C_DETERMINISM_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " second create status");

    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(rng_a, RNG_C_SAMPLE_COUNT, out_a),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " first exact-stem call status");
    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(rng_b, RNG_C_SAMPLE_COUNT, out_b),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " second exact-stem call status");

    fb_rng_test_assert_complex_float_arrays_match(
        out_a, out_b, RNG_C_SAMPLE_COUNT, RNG_C_COMPARE_TOL,
        RNG_C_LABEL " same-seed exact-stem real samples match",
        RNG_C_LABEL " same-seed exact-stem imaginary samples match");

    for (int i = 0; i < RNG_C_SAMPLE_COUNT; ++i)
        RNG_C_ASSERT_SAMPLE(out_a[i]);
    RNG_C_AFTER_SAMPLES(out_a, RNG_C_SAMPLE_COUNT);

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_rng_c_exact_stem_rejects_invalid_arguments(void) {
    TEST_CASE(RNG_C_LABEL " exact stem rejects common invalid arguments");

    fb_rng_state_t *rng = NULL;
    float _Complex out[1] = {0};

    ASSERT_EQ_INT((int)RNG_C_CREATE_FN(&rng, RNG_C_INVALID_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_C_LABEL " invalid-arg create status");
    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(NULL, 1, out), (int)FB_STATUS_INVALID_ARG,
                  RNG_C_LABEL " null-state status");
    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(rng, 1, NULL), (int)FB_STATUS_INVALID_ARG,
                  RNG_C_LABEL " null-output status");
    ASSERT_EQ_INT((int)RNG_C_INTERNAL_CALL(rng, -1, out), (int)FB_STATUS_INVALID_ARG,
                  RNG_C_LABEL " negative-count status");

    RNG_C_EXTRA_INVALID_ASSERTS(rng, out);

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE(RNG_C_SUITE_NAME);
    test_rng_c_exact_stem_matches_public_wrapper();
    test_rng_c_exact_stem_is_deterministic();
    test_rng_c_exact_stem_rejects_invalid_arguments();
    print_test_summary(RNG_C_SUITE_NAME);
    return global_stats.failed_tests > 0 ? 1 : 0;
}

#endif