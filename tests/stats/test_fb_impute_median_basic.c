#include "fb_stats.h"
#include "test_common.h"

static void assert_float_array_eq(const float *actual, const float *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_FLT(actual[index], expected[index], 1.0e-6f, label);
    }
}

static void test_fb_impute_median_invalid_args(void) {
    TEST_SUITE("fb_impute_median basic");
    TEST_CASE("fb_impute_median rejects invalid arguments");

    {
        float data[1] = {1.0f};
        int mask[1] = {0};
        float out[1] = {0.0f};
        fb_status_t status = fb_impute_median(NULL, mask, 1, 1, out);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_median null data");
        status = fb_impute_median(data, NULL, 1, 1, out);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_median null mask");
        status = fb_impute_median(data, mask, 1, 0, out);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_impute_median zero features");
    }
}

static void test_fb_impute_median_replaces_missing_values_with_column_median(void) {
    TEST_CASE("fb_impute_median fills missing entries with the column median");

    {
        const float data[8] = {
            1.0f, 10.0f,
            100.0f, 20.0f,
            -999.0f, 30.0f,
            4.0f, -999.0f,
        };
        const int mask[8] = {
            0, 0,
            0, 0,
            1, 0,
            0, 1,
        };
        const float expected[8] = {
            1.0f, 10.0f,
            100.0f, 20.0f,
            4.0f, 30.0f,
            4.0f, 20.0f,
        };
        float imputed[8] = {0.0f};
        fb_status_t status = fb_impute_median(data, mask, 4, 2, imputed);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_impute_median success");
        assert_float_array_eq(imputed, expected, 8, "fb_impute_median output");
    }
}

static void test_fb_impute_median_leaves_all_missing_column_unchanged(void) {
    TEST_CASE("fb_impute_median leaves an all-missing column unchanged");

    {
        const float data[4] = {
            -1.0f, 10.0f,
            -2.0f, 20.0f,
        };
        const int mask[4] = {
            1, 0,
            1, 0,
        };
        const float expected[4] = {
            -1.0f, 10.0f,
            -2.0f, 20.0f,
        };
        float imputed[4] = {0.0f};
        fb_status_t status = fb_impute_median(data, mask, 2, 2, imputed);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_impute_median all-missing success");
        assert_float_array_eq(imputed, expected, 4, "fb_impute_median all-missing output");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_impute_median_invalid_args();
    test_fb_impute_median_replaces_missing_values_with_column_median();
    test_fb_impute_median_leaves_all_missing_column_unchanged();
    print_test_summary("fb_impute_median");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}