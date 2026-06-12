#ifndef TEST_SPLINE_HELPERS_H
#define TEST_SPLINE_HELPERS_H

#include "fb_stats.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static fb_status_t create_identity_linear_spline(fb_spline_t **handle) {
    const float x[3] = {0.0f, 1.0f, 2.0f};
    return fb_spline_create_1d_linear(x, x, 3, handle);
}

static fb_status_t create_slope_two_linear_spline(fb_spline_t **handle) {
    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {0.0f, 2.0f, 4.0f};
    return fb_spline_create_1d_linear(x, y, 3, handle);
}

static fb_status_t create_plane_spline_2d(int cubic, fb_spline_t **handle) {
    const float x[2] = {0.0f, 1.0f};
    const float y[2] = {0.0f, 1.0f};
    const float z[4] = {
        0.0f, 1.0f,
        1.0f, 2.0f
    };

    if (cubic) {
        return fb_spline_create_2d_cubic(x, y, z, 2, 2, 0, handle);
    }

    return fb_spline_create_2d_linear(x, y, z, 2, 2, handle);
}

#endif