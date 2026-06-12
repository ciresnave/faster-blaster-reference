#include "fb_stats.h"
#include "test_common.h"

static void assert_float_array_eq(const float *actual, const float *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_FLT(actual[index], expected[index], 1.0e-6f, label);
    }
}

static void test_fb_impute_knn_invalid_args(void) {
    TEST_SUITE("fb_impute_knn basic");
    TEST_CASE("fb_impute_knn rejects invalid arguments");

    {
        float data[1] = {1.0f};
        int mask[1] = {0};
        float out[1] = {0.0f};
        fb_status_t status = fb_impute_knn(NULL, mask, 1, 1, 1, out);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_knn null data");
        status = fb_impute_knn(data, NULL, 1, 1, 1, out);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_knn null mask");
        status = fb_impute_knn(data, mask, 1, 1, 0, out);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_knn nonpositive k");
    }
}

static void test_fb_impute_knn_uses_nearest_neighbor_values(void) {
    TEST_CASE("fb_impute_knn fills missing entries from nearest neighbors");

    {
        const float data[6] = {
            0.0f, 10.0f,
            10.0f, 30.0f,
            1.0f, -999.0f,
        };
        const int mask[6] = {
            0, 0,
            0, 0,
            0, 1,
        };
        const float expected[6] = {
            0.0f, 10.0f,
            10.0f, 30.0f,
            1.0f, 10.0f,
        };
        float imputed[6] = {0.0f};
        fb_status_t status = fb_impute_knn(data, mask, 3, 2, 1, imputed);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_impute_knn success");
        assert_float_array_eq(imputed, expected, 6, "fb_impute_knn output");
    }
}

static void test_fb_impute_knn_uses_zero_when_no_neighbor_has_observed_value(void) {
    TEST_CASE("fb_impute_knn uses zero when no candidate has an observed value");

    {
        const float data[4] = {
            1.0f, -999.0f,
            2.0f, -999.0f,
        };
        const int mask[4] = {
            0, 1,
            0, 1,
        };
        const float expected[4] = {
            1.0f, 0.0f,
            2.0f, 0.0f,
        };
        float imputed[4] = {0.0f};
        fb_status_t status = fb_impute_knn(data, mask, 2, 2, 2, imputed);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_impute_knn no-neighbor success");
        assert_float_array_eq(imputed, expected, 4, "fb_impute_knn no-neighbor output");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_impute_knn_invalid_args();
    test_fb_impute_knn_uses_nearest_neighbor_values();
    test_fb_impute_knn_uses_zero_when_no_neighbor_has_observed_value();
    print_test_summary("fb_impute_knn");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}