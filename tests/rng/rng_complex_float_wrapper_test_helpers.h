#ifndef RNG_COMPLEX_FLOAT_WRAPPER_TEST_HELPERS_H
#define RNG_COMPLEX_FLOAT_WRAPPER_TEST_HELPERS_H

#include "fb_rng.h"
#include "test_common.h"

#include <math.h>

static inline void fb_rng_test_assert_complex_float_arrays_match(
    const float _Complex *actual,
    const float _Complex *expected,
    int n,
    float tol,
    const char *real_msg,
    const char *imag_msg) {
    for (int i = 0; i < n; ++i) {
        ASSERT_EQ_FLT(crealf(actual[i]), crealf(expected[i]), tol, real_msg);
        ASSERT_EQ_FLT(cimagf(actual[i]), cimagf(expected[i]), tol, imag_msg);
    }
}

static inline void fb_rng_test_assert_complex_float_imag_zero(
    const float _Complex *values,
    int n,
    float tol,
    const char *msg) {
    for (int i = 0; i < n; ++i)
        ASSERT_EQ_FLT(cimagf(values[i]), 0.0F, tol, msg);
}

static inline int fb_rng_test_complex_float_real_values_vary(
    const float _Complex *values,
    int n,
    float tol) {
    for (int i = 1; i < n; ++i) {
        if (fabsf(crealf(values[i]) - crealf(values[0])) > tol)
            return 1;
    }
    return 0;
}

#endif