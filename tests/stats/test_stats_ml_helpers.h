#ifndef TEST_STATS_ML_HELPERS_H
#define TEST_STATS_ML_HELPERS_H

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

static void assert_int_array_equal(const int *actual, const int *expected, int n, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_INT(actual[i], expected[i], label);
    }
}

static fb_status_t fit_simple_tree_model(fb_tree_model_t **model) {
    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    return fb_decision_tree_fit(X, y, 4, 1, 2, 2, model);
}

static fb_status_t fit_simple_pca_model(fb_pca_model_t **model) {
    const float data[3] = {1.0f, 2.0f, 3.0f};
    return fb_pca_fit(data, 3, 1, 1, model);
}

#endif