#ifndef RNG_S_WRAPPER_DIRECT_TEST_TEMPLATE_H
#define RNG_S_WRAPPER_DIRECT_TEST_TEMPLATE_H

#include "fb_rng.h"
#include "test_common.h"

#include <math.h>

#ifndef RNG_S_SUITE_NAME
#error "RNG_S_SUITE_NAME must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_LABEL
#error "RNG_S_LABEL must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_CREATE_FN
#error "RNG_S_CREATE_FN must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_MATCH_SEED
#error "RNG_S_MATCH_SEED must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_DETERMINISM_SEED
#define RNG_S_DETERMINISM_SEED RNG_S_MATCH_SEED
#endif

#ifndef RNG_S_INVALID_SEED
#define RNG_S_INVALID_SEED (RNG_S_MATCH_SEED + 1ULL)
#endif

#ifndef RNG_S_SAMPLE_COUNT
#define RNG_S_SAMPLE_COUNT 6
#endif

#ifndef RNG_S_COMPARE_TOL
#define RNG_S_COMPARE_TOL 0.0F
#endif

#ifndef RNG_S_PUBLIC_CALL
#error "RNG_S_PUBLIC_CALL must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_INTERNAL_CALL
#error "RNG_S_INTERNAL_CALL must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_ASSERT_SAMPLE
#error "RNG_S_ASSERT_SAMPLE must be defined before including rng_s_wrapper_direct_test_template.h"
#endif

#ifndef RNG_S_AFTER_SAMPLES
#define RNG_S_AFTER_SAMPLES(SAMPLES, COUNT) \
    do {                                     \
        (void)(SAMPLES);                     \
        (void)(COUNT);                       \
    } while (0)
#endif

#ifndef RNG_S_EXTRA_INVALID_ASSERTS
#define RNG_S_EXTRA_INVALID_ASSERTS(STATE, OUTPUT) \
    do {                                           \
        (void)(STATE);                             \
        (void)(OUTPUT);                            \
    } while (0)
#endif

static void test_rng_s_exact_stem_matches_public_wrapper(void) {
    TEST_CASE(RNG_S_LABEL " exact stem matches the public wrapper for the same seed");

    fb_rng_state_t *rng_public = NULL;
    fb_rng_state_t *rng_internal = NULL;
    float public_out[RNG_S_SAMPLE_COUNT] = {0};
    float internal_out[RNG_S_SAMPLE_COUNT] = {0};

    ASSERT_EQ_INT((int)RNG_S_CREATE_FN(&rng_public, RNG_S_MATCH_SEED), (int)FB_STATUS_SUCCESS,
                  RNG_S_LABEL " public create status");
    ASSERT_EQ_INT((int)RNG_S_CREATE_FN(&rng_internal, RNG_S_MATCH_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " internal create status");

    ASSERT_EQ_INT((int)RNG_S_PUBLIC_CALL(rng_public, RNG_S_SAMPLE_COUNT, public_out),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " public call status");
    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(rng_internal, RNG_S_SAMPLE_COUNT, internal_out),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " internal call status");

    ASSERT_TRUE(compare_float_array_ieee(public_out, internal_out, RNG_S_SAMPLE_COUNT,
                                         RNG_S_COMPARE_TOL),
                RNG_S_LABEL " wrapper output matches exact stem output");

    fb_rng_destroy(rng_public);
    fb_rng_destroy(rng_internal);
}

static void test_rng_s_exact_stem_is_deterministic(void) {
    TEST_CASE(RNG_S_LABEL " exact stem produces deterministic samples for the same seed");

    fb_rng_state_t *rng_a = NULL;
    fb_rng_state_t *rng_b = NULL;
    float out_a[RNG_S_SAMPLE_COUNT] = {0};
    float out_b[RNG_S_SAMPLE_COUNT] = {0};

    ASSERT_EQ_INT((int)RNG_S_CREATE_FN(&rng_a, RNG_S_DETERMINISM_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " first create status");
    ASSERT_EQ_INT((int)RNG_S_CREATE_FN(&rng_b, RNG_S_DETERMINISM_SEED),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " second create status");

    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(rng_a, RNG_S_SAMPLE_COUNT, out_a),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " first exact-stem call status");
    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(rng_b, RNG_S_SAMPLE_COUNT, out_b),
                  (int)FB_STATUS_SUCCESS, RNG_S_LABEL " second exact-stem call status");

    ASSERT_TRUE(compare_float_array_ieee(out_a, out_b, RNG_S_SAMPLE_COUNT, RNG_S_COMPARE_TOL),
                RNG_S_LABEL " same-seed exact-stem samples match");

    for (int i = 0; i < RNG_S_SAMPLE_COUNT; ++i)
        RNG_S_ASSERT_SAMPLE(out_a[i]);
    RNG_S_AFTER_SAMPLES(out_a, RNG_S_SAMPLE_COUNT);

    fb_rng_destroy(rng_a);
    fb_rng_destroy(rng_b);
}

static void test_rng_s_exact_stem_rejects_invalid_arguments(void) {
    TEST_CASE(RNG_S_LABEL " exact stem rejects common invalid arguments");

    fb_rng_state_t *rng = NULL;
    float out[1] = {0};

    ASSERT_EQ_INT((int)RNG_S_CREATE_FN(&rng, RNG_S_INVALID_SEED), (int)FB_STATUS_SUCCESS,
                  RNG_S_LABEL " invalid-arg create status");
    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(NULL, 1, out), (int)FB_STATUS_INVALID_ARG,
                  RNG_S_LABEL " null-state status");
    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(rng, 1, NULL), (int)FB_STATUS_INVALID_ARG,
                  RNG_S_LABEL " null-output status");
    ASSERT_EQ_INT((int)RNG_S_INTERNAL_CALL(rng, -1, out), (int)FB_STATUS_INVALID_ARG,
                  RNG_S_LABEL " negative-count status");

    RNG_S_EXTRA_INVALID_ASSERTS(rng, out);

    fb_rng_destroy(rng);
}

int main(void) {
    TEST_SUITE(RNG_S_SUITE_NAME);
    test_rng_s_exact_stem_matches_public_wrapper();
    test_rng_s_exact_stem_is_deterministic();
    test_rng_s_exact_stem_rejects_invalid_arguments();
    print_test_summary(RNG_S_SUITE_NAME);
    return global_stats.failed_tests > 0 ? 1 : 0;
}

#endif