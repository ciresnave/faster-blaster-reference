/* Additional edge-case coverage for sgebak_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_matrix_unchanged_f(const float *actual, const float *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(expected[index], actual[index], 0.0F, message);
    }
}

static void assert_guard_rows_unchanged_f(const float *actual, const float *expected, int ldv, int n, int m,
                                          const char *label) {
    for (int col = 0; col < m; col++) {
        for (int row = n; row < ldv; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            ASSERT_EQ_FLT(expected[row + (col * ldv)], actual[row + (col * ldv)], 0.0F, message);
        }
    }
}

static void test_sgebak_basic_v2(void) {
    TEST_SUITE("sgebak_ basic v2");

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
        float scale[4] = {10.0F, 2.0F, 0.5F, 7.0F};
        float v[12] = {
            1.0F, 2.0F, 4.0F, 8.0F, 101.0F, 102.0F,
            3.0F, 6.0F, 9.0F, 12.0F, 103.0F, 104.0F,
        };
        float expected[12];

        memcpy(expected, v, sizeof(v));
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "sgebak_ right-side subset range non-unit leading dimension info");
        ASSERT_EQ_FLT(1.0F, v[0], 1.0e-6F, "sgebak_ right-side subset range row0 col0 unchanged");
        ASSERT_EQ_FLT(4.0F, v[1], 1.0e-6F, "sgebak_ right-side subset range row1 col0 scaled");
        ASSERT_EQ_FLT(2.0F, v[2], 1.0e-6F, "sgebak_ right-side subset range row2 col0 scaled");
        ASSERT_EQ_FLT(8.0F, v[3], 1.0e-6F, "sgebak_ right-side subset range row3 col0 unchanged");
        ASSERT_EQ_FLT(3.0F, v[6], 1.0e-6F, "sgebak_ right-side subset range row0 col1 unchanged");
        ASSERT_EQ_FLT(12.0F, v[7], 1.0e-6F, "sgebak_ right-side subset range row1 col1 scaled");
        ASSERT_EQ_FLT(4.5F, v[8], 1.0e-6F, "sgebak_ right-side subset range row2 col1 scaled");
        ASSERT_EQ_FLT(12.0F, v[9], 1.0e-6F, "sgebak_ right-side subset range row3 col1 unchanged");
        assert_guard_rows_unchanged_f(v, expected, ldv, n, m,
                                      "sgebak_ right-side subset range non-unit leading dimension");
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
        float scale[4] = {1.0F, 4.0F, 0.5F, 1.0F};
        float v[5] = {5.0F, 8.0F, 1.0F, 7.0F, 200.0F};
        float expected[5];

        memcpy(expected, v, sizeof(v));
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "sgebak_ left-side subset range non-unit leading dimension info");
        ASSERT_EQ_FLT(5.0F, v[0], 1.0e-6F, "sgebak_ left-side subset range row0 unchanged");
        ASSERT_EQ_FLT(2.0F, v[1], 1.0e-6F, "sgebak_ left-side subset range row1 divided");
        ASSERT_EQ_FLT(2.0F, v[2], 1.0e-6F, "sgebak_ left-side subset range row2 divided");
        ASSERT_EQ_FLT(7.0F, v[3], 1.0e-6F, "sgebak_ left-side subset range row3 unchanged");
        assert_guard_rows_unchanged_f(v, expected, ldv, n, m,
                                      "sgebak_ left-side subset range non-unit leading dimension");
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
        float scale[3] = {9.0F, 3.0F, 7.0F};
        float v[10] = {
            1.0F, 2.0F, 3.0F, 91.0F, 92.0F,
            4.0F, 5.0F, 6.0F, 93.0F, 94.0F,
        };
        float expected[10];

        memcpy(expected, v, sizeof(v));
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "sgebak_ job=N subset range non-unit leading dimension info");
        assert_matrix_unchanged_f(v, expected, 10, "sgebak_ job=N subset range non-unit leading dimension");
    }
}

int main(void) {
    srand(42);
    test_sgebak_basic_v2();
    print_test_summary("sgebak_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}