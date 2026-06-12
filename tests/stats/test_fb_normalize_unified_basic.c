#include "fb_stats.h"
#include "fb_unified.h"
#include "test_common.h"

#include <math.h>
#include <stdio.h>

static void assert_vector_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_normalize_unified_layer_affine(void) {
    float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float gamma[4] = {1.0f, 0.5f, 2.0f, -1.0f};
    float beta[4] = {0.0f, 1.0f, -1.0f, 2.0f};
    float eps = 1e-6f;
    float mean = 2.5f;
    float inv = 1.0f / sqrtf(1.25f + eps);
    float expected[4] = {
        gamma[0] * ((input[0] - mean) * inv) + beta[0],
        gamma[1] * ((input[1] - mean) * inv) + beta[1],
        gamma[2] * ((input[2] - mean) * inv) + beta[2],
        gamma[3] * ((input[3] - mean) * inv) + beta[3],
    };

    fb_status_t st = fb_normalize_unified(4, input, output, FB_NORM_LAYER, 0, eps, gamma, beta, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified layer status");
    assert_vector_close(output, expected, 4, 1e-5f, "normalize_unified layer");
}

static void test_fb_normalize_unified_batch_scalar_affine(void) {
    float input[4] = {1.0f, 2.0f, 4.0f, 5.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float gamma[1] = {2.0f};
    float beta[1] = {-1.0f};
    float eps = 1e-6f;
    float mean = 3.0f;
    float inv = 1.0f / sqrtf(2.5f + eps);
    float expected[4] = {
        gamma[0] * ((input[0] - mean) * inv) + beta[0],
        gamma[0] * ((input[1] - mean) * inv) + beta[0],
        gamma[0] * ((input[2] - mean) * inv) + beta[0],
        gamma[0] * ((input[3] - mean) * inv) + beta[0],
    };

    fb_status_t st = fb_normalize_unified(4, input, output, FB_NORM_BATCH, 1, eps, gamma, beta, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified batch status");
    assert_vector_close(output, expected, 4, 1e-5f, "normalize_unified batch");
}

static void test_fb_normalize_unified_group_affine(void) {
    float input[4] = {1.0f, 3.0f, 5.0f, 7.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float gamma[4] = {1.0f, 1.0f, 0.5f, 0.5f};
    float beta[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    float eps = 1e-6f;
    float inv = 1.0f / sqrtf(1.0f + eps);
    float expected[4] = {
        -inv,
        inv,
        1.0f - (0.5f * inv),
        1.0f + (0.5f * inv),
    };

    fb_status_t st = fb_normalize_unified(4, input, output, FB_NORM_GROUP, 0, eps, gamma, beta, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified group status");
    assert_vector_close(output, expected, 4, 1e-5f, "normalize_unified group");
}

static void test_fb_normalize_unified_instance_matches_layer(void) {
    float input[3] = {2.0f, 4.0f, 6.0f};
    float layer_output[3] = {0.0f, 0.0f, 0.0f};
    float instance_output[3] = {0.0f, 0.0f, 0.0f};
    float eps = 1e-6f;

    fb_status_t st = fb_normalize_unified(3, input, layer_output, FB_NORM_LAYER, 0, eps, NULL, NULL, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified layer flat status");

    st = fb_normalize_unified(3, input, instance_output, FB_NORM_INSTANCE, 0, eps, NULL, NULL, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified instance flat status");
    assert_vector_close(instance_output, layer_output, 3, 1e-5f, "normalize_unified instance flat");
}

static void test_fb_normalize_unified_zscore_direct_enum(void) {
    float input[4] = {0.0f, 2.0f, 1.0f, 3.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float eps = 1e-6f;
    float inv = 1.0f / sqrtf(1.25f + eps);
    float expected[4] = {
        (0.0f - 1.5f) * inv,
        (2.0f - 1.5f) * inv,
        (1.0f - 1.5f) * inv,
        (3.0f - 1.5f) * inv,
    };

    fb_status_t st = fb_normalize_unified(4, input, output, FB_NORM_ZSCORE, 0, eps, NULL, NULL, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize_unified zscore status");
    assert_vector_close(output, expected, 4, 1e-5f, "normalize_unified zscore");
}

static void test_fb_normalize_unified_invalid_args(void) {
    float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t st = fb_normalize_unified(4, input, output, FB_NORM_GROUP, 0, 1e-6f, NULL, NULL, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "normalize_unified invalid groups");

    st = fb_normalize_unified(4, input, output, FB_NORM_LAYER, 2, 1e-6f, NULL, NULL, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "normalize_unified invalid mode");
}

static void test_fb_normalize_legacy_and_unified_mapping(void) {
    float input_l1[3] = {-1.0f, 2.0f, -3.0f};
    float output_l1[3] = {0.0f, 0.0f, 0.0f};
    float expected_l1[3] = {-1.0f / 6.0f, 2.0f / 6.0f, -3.0f / 6.0f};

    float input_l2[3] = {3.0f, 4.0f, 0.0f};
    float output_l2[3] = {0.0f, 0.0f, 0.0f};
    float expected_l2[3] = {0.6f, 0.8f, 0.0f};

    float input_max[4] = {-2.0f, 1.0f, 4.0f, -3.0f};
    float output_max[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float expected_max[4] = {-0.5f, 0.25f, 1.0f, -0.75f};

    fb_status_t st = fb_normalize(input_l1, 3, 1, output_l1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize legacy l1 status");
    assert_vector_close(output_l1, expected_l1, 3, 1e-6f, "normalize legacy l1");

    st = fb_normalize(input_l2, 3, 2, output_l2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize legacy l2 status");
    assert_vector_close(output_l2, expected_l2, 3, 1e-6f, "normalize legacy l2");

    st = fb_normalize(input_max, 4, 3, output_max);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize legacy max status");
    assert_vector_close(output_max, expected_max, 4, 1e-6f, "normalize legacy max");

    st = fb_normalize(input_l2, 3, FB_NORM_L2, output_l2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "normalize unified l2 status");
    assert_vector_close(output_l2, expected_l2, 3, 1e-6f, "normalize unified l2");
}

int main(void) {
    printf("=== fb_normalize_unified flat-wrapper tests ===\n");
    test_fb_normalize_unified_layer_affine();
    test_fb_normalize_unified_batch_scalar_affine();
    test_fb_normalize_unified_group_affine();
    test_fb_normalize_unified_instance_matches_layer();
    test_fb_normalize_unified_zscore_direct_enum();
    test_fb_normalize_unified_invalid_args();
    test_fb_normalize_legacy_and_unified_mapping();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}