#ifndef TEST_CHEM_HELPERS_H
#define TEST_CHEM_HELPERS_H

#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

#endif