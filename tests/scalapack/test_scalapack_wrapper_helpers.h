#pragma once

#include "../test_common.h"

#include <math.h>
#include <stdio.h>

static void fill_desc(int *desc, int seed) {
    int index;

    for (index = 0; index < 9; ++index) {
        desc[index] = seed + (index * 3);
    }
}

static void assert_f32_array_eq(const float *actual, const float *expected, int length, float tol, const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, message);
    }
}

static void assert_f64_array_eq(const double *actual, const double *expected, int length, double tol,
                                const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_TRUE(fabs(actual[index] - expected[index]) <= tol, message);
    }
}

static void assert_i32_array_eq(const int *actual, const int *expected, int length, const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}