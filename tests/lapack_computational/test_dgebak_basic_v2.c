/* Additional edge-case coverage for dgebak_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_matrix_unchanged_d(const double *actual, const double *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_DBL(expected[index], actual[index], 0.0, message);
    }
}

static void assert_guard_rows_unchanged_d(const double *actual, const double *expected, int ldv, int n, int m,
                                          const char *label) {
    for (int col = 0; col < m; col++) {
        for (int row = n; row < ldv; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            ASSERT_EQ_DBL(expected[row + (col * ldv)], actual[row + (col * ldv)], 0.0, message);
        }
    }
}

static void test_dgebak_basic_v2(void) {
    TEST_SUITE("dgebak_ basic v2");

    TEST_CASE("right-side subset range with non-unit leading dimension scales only active rows");
    {
        char job = 'S';
        char side = 'R';
        int n = 4;
        int ilo = 2;
        int ihi = 3;
        int m = 2;
        int ldv = 6;
        int info = -1;
        double scale[4] = {10.0, 2.0, 0.5, 7.0};
        double v[12] = {
            1.0, 2.0, 4.0, 8.0, 101.0, 102.0,
            3.0, 6.0, 9.0, 12.0, 103.0, 104.0,
        };
        double expected[12];

        memcpy(expected, v, sizeof(v));
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "dgebak_ right-side subset range non-unit leading dimension info");
        ASSERT_EQ_DBL(1.0, v[0], 1.0e-12, "dgebak_ right-side subset range row0 col0 unchanged");
        ASSERT_EQ_DBL(4.0, v[1], 1.0e-12, "dgebak_ right-side subset range row1 col0 scaled");
        ASSERT_EQ_DBL(2.0, v[2], 1.0e-12, "dgebak_ right-side subset range row2 col0 scaled");
        ASSERT_EQ_DBL(8.0, v[3], 1.0e-12, "dgebak_ right-side subset range row3 col0 unchanged");
        ASSERT_EQ_DBL(3.0, v[6], 1.0e-12, "dgebak_ right-side subset range row0 col1 unchanged");
        ASSERT_EQ_DBL(12.0, v[7], 1.0e-12, "dgebak_ right-side subset range row1 col1 scaled");
        ASSERT_EQ_DBL(4.5, v[8], 1.0e-12, "dgebak_ right-side subset range row2 col1 scaled");
        ASSERT_EQ_DBL(12.0, v[9], 1.0e-12, "dgebak_ right-side subset range row3 col1 unchanged");
        assert_guard_rows_unchanged_d(v, expected, ldv, n, m,
                                      "dgebak_ right-side subset range non-unit leading dimension");
    }

    TEST_CASE("left-side subset range with non-unit leading dimension divides only active rows");
    {
        char job = 'S';
        char side = 'L';
        int n = 4;
        int ilo = 2;
        int ihi = 3;
        int m = 1;
        int ldv = 5;
        int info = -1;
        double scale[4] = {1.0, 4.0, 0.5, 1.0};
        double v[5] = {5.0, 8.0, 1.0, 7.0, 200.0};
        double expected[5];

        memcpy(expected, v, sizeof(v));
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "dgebak_ left-side subset range non-unit leading dimension info");
        ASSERT_EQ_DBL(5.0, v[0], 1.0e-12, "dgebak_ left-side subset range row0 unchanged");
        ASSERT_EQ_DBL(2.0, v[1], 1.0e-12, "dgebak_ left-side subset range row1 divided");
        ASSERT_EQ_DBL(2.0, v[2], 1.0e-12, "dgebak_ left-side subset range row2 divided");
        ASSERT_EQ_DBL(7.0, v[3], 1.0e-12, "dgebak_ left-side subset range row3 unchanged");
        assert_guard_rows_unchanged_d(v, expected, ldv, n, m,
                                      "dgebak_ left-side subset range non-unit leading dimension");
    }

    TEST_CASE("job=N subset range with non-unit leading dimension preserves all rows");
    {
        char job = 'N';
        char side = 'R';
        int n = 3;
        int ilo = 2;
        int ihi = 2;
        int m = 2;
        int ldv = 5;
        int info = -1;
        double scale[3] = {9.0, 3.0, 7.0};
        double v[10] = {
            1.0, 2.0, 3.0, 91.0, 92.0,
            4.0, 5.0, 6.0, 93.0, 94.0,
        };
        double expected[10];

        memcpy(expected, v, sizeof(v));
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "dgebak_ job=N subset range non-unit leading dimension info");
        assert_matrix_unchanged_d(v, expected, 10, "dgebak_ job=N subset range non-unit leading dimension");
    }
}

int main(void) {
    srand(42);
    test_dgebak_basic_v2();
    print_test_summary("dgebak_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}