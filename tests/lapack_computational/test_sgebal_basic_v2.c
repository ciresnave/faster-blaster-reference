/* Additional edge-case coverage for sgebal_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_array_unchanged_f(const float *actual, const float *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(expected[index], actual[index], 0.0F, message);
    }
}

static void assert_guard_rows_unchanged_f(const float *actual, const float *expected, int lda, int n, const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < lda; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            ASSERT_EQ_FLT(expected[row + (col * lda)], actual[row + (col * lda)], 0.0F, message);
        }
    }
}

static void test_sgebal_basic_v2(void) {
    TEST_SUITE("sgebal_ basic v2");

    TEST_CASE("offset non-unit leading dimension with job=N preserves guard rows");
    {
        char job = 'N';
        int n = 3;
        int lda = 5;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float a[15] = {
            1.0F, 4.0F, 7.0F, 71.0F, 72.0F,
            2.0F, 5.0F, 8.0F, 73.0F, 74.0F,
            3.0F, 6.0F, 9.0F, 75.0F, 76.0F,
        };
        float expected[15];
        float scale[3] = {-1.0F, -1.0F, -1.0F};

        memcpy(expected, a, sizeof(a));
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "sgebal_ offset non-unit leading dimension job=N info");
        ASSERT_EQ_INT(1, ilo, "sgebal_ offset non-unit leading dimension job=N ilo");
        ASSERT_EQ_INT(3, ihi, "sgebal_ offset non-unit leading dimension job=N ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "sgebal_ offset non-unit leading dimension job=N scale0");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "sgebal_ offset non-unit leading dimension job=N scale1");
        ASSERT_EQ_FLT(1.0F, scale[2], 1.0e-6F, "sgebal_ offset non-unit leading dimension job=N scale2");
        assert_array_unchanged_f(a, expected, 15, "sgebal_ offset non-unit leading dimension job=N matrix");
    }

    TEST_CASE("offset non-unit leading dimension with job=S rescales active block");
    {
        char job = 'S';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float a[8] = {
            1.0F, 0.001F, 81.0F, 82.0F,
            1000.0F, 1.0F, 83.0F, 84.0F,
        };
        float expected[8];
        float scale[2] = {0.0F, 0.0F};

        memcpy(expected, a, sizeof(a));
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "sgebal_ offset non-unit leading dimension job=S info");
        ASSERT_EQ_INT(1, ilo, "sgebal_ offset non-unit leading dimension job=S ilo");
        ASSERT_EQ_INT(2, ihi, "sgebal_ offset non-unit leading dimension job=S ihi");
        ASSERT_TRUE((fabsf(scale[0] - 1.0F) > 1.0e-6F) || (fabsf(scale[1] - 1.0F) > 1.0e-6F),
                    "sgebal_ offset non-unit leading dimension job=S nontrivial scaling");
        ASSERT_TRUE(isfinite(a[0]) && isfinite(a[1]) && isfinite(a[4]) && isfinite(a[5]),
                    "sgebal_ offset non-unit leading dimension job=S finite active block");
        assert_guard_rows_unchanged_f(a, expected, lda, n, "sgebal_ offset non-unit leading dimension job=S");
    }

    TEST_CASE("lowercase job=b with offset non-unit leading dimension keeps diagonal matrix unchanged");
    {
        char job = 'b';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float a[8] = {
            42.0F, 0.0F, 91.0F, 92.0F,
            0.0F, 21.0F, 93.0F, 94.0F,
        };
        float expected[8];
        float scale[2] = {0.0F, 0.0F};

        memcpy(expected, a, sizeof(a));
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "sgebal_ lowercase offset non-unit leading dimension info");
        ASSERT_EQ_INT(1, ilo, "sgebal_ lowercase offset non-unit leading dimension ilo");
        ASSERT_EQ_INT(2, ihi, "sgebal_ lowercase offset non-unit leading dimension ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "sgebal_ lowercase offset non-unit leading dimension scale0");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "sgebal_ lowercase offset non-unit leading dimension scale1");
        assert_array_unchanged_f(a, expected, 8, "sgebal_ lowercase offset non-unit leading dimension matrix");
    }
}

int main(void) {
    srand(42);
    test_sgebal_basic_v2();
    print_test_summary("sgebal_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
