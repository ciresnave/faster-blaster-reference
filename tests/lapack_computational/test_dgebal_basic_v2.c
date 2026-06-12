/* Additional edge-case coverage for dgebal_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_array_unchanged_d(const double *actual, const double *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_DBL(expected[index], actual[index], 0.0, message);
    }
}

static void assert_guard_rows_unchanged_d(const double *actual, const double *expected, int lda, int n, const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < lda; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            ASSERT_EQ_DBL(expected[row + (col * lda)], actual[row + (col * lda)], 0.0, message);
        }
    }
}

static void test_dgebal_basic_v2(void) {
    TEST_SUITE("dgebal_ basic v2");

    TEST_CASE("offset non-unit leading dimension with job=N preserves guard rows");
    {
        char job = 'N';
        int n = 3;
        int lda = 5;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double a[15] = {
            1.0, 4.0, 7.0, 71.0, 72.0,
            2.0, 5.0, 8.0, 73.0, 74.0,
            3.0, 6.0, 9.0, 75.0, 76.0,
        };
        double expected[15];
        double scale[3] = {-1.0, -1.0, -1.0};

        memcpy(expected, a, sizeof(a));
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "dgebal_ offset non-unit leading dimension job=N info");
        ASSERT_EQ_INT(1, ilo, "dgebal_ offset non-unit leading dimension job=N ilo");
        ASSERT_EQ_INT(3, ihi, "dgebal_ offset non-unit leading dimension job=N ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "dgebal_ offset non-unit leading dimension job=N scale0");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "dgebal_ offset non-unit leading dimension job=N scale1");
        ASSERT_EQ_DBL(1.0, scale[2], 1.0e-12, "dgebal_ offset non-unit leading dimension job=N scale2");
        assert_array_unchanged_d(a, expected, 15, "dgebal_ offset non-unit leading dimension job=N matrix");
    }

    TEST_CASE("offset non-unit leading dimension with job=S rescales active block");
    {
        char job = 'S';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double a[8] = {
            1.0, 0.001, 81.0, 82.0,
            1000.0, 1.0, 83.0, 84.0,
        };
        double expected[8];
        double scale[2] = {0.0, 0.0};

        memcpy(expected, a, sizeof(a));
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "dgebal_ offset non-unit leading dimension job=S info");
        ASSERT_EQ_INT(1, ilo, "dgebal_ offset non-unit leading dimension job=S ilo");
        ASSERT_EQ_INT(2, ihi, "dgebal_ offset non-unit leading dimension job=S ihi");
        ASSERT_TRUE((fabs(scale[0] - 1.0) > 1.0e-12) || (fabs(scale[1] - 1.0) > 1.0e-12),
                    "dgebal_ offset non-unit leading dimension job=S nontrivial scaling");
        ASSERT_TRUE(isfinite(a[0]) && isfinite(a[1]) && isfinite(a[4]) && isfinite(a[5]),
                    "dgebal_ offset non-unit leading dimension job=S finite active block");
        assert_guard_rows_unchanged_d(a, expected, lda, n, "dgebal_ offset non-unit leading dimension job=S");
    }

    TEST_CASE("lowercase job=b with offset non-unit leading dimension keeps diagonal matrix unchanged");
    {
        char job = 'b';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double a[8] = {
            42.0, 0.0, 91.0, 92.0,
            0.0, 21.0, 93.0, 94.0,
        };
        double expected[8];
        double scale[2] = {0.0, 0.0};

        memcpy(expected, a, sizeof(a));
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "dgebal_ lowercase offset non-unit leading dimension info");
        ASSERT_EQ_INT(1, ilo, "dgebal_ lowercase offset non-unit leading dimension ilo");
        ASSERT_EQ_INT(2, ihi, "dgebal_ lowercase offset non-unit leading dimension ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "dgebal_ lowercase offset non-unit leading dimension scale0");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "dgebal_ lowercase offset non-unit leading dimension scale1");
        assert_array_unchanged_d(a, expected, 8, "dgebal_ lowercase offset non-unit leading dimension matrix");
    }
}

int main(void) {
    srand(42);
    test_dgebal_basic_v2();
    print_test_summary("dgebal_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
