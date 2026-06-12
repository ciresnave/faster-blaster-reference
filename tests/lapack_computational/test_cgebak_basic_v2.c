/* Additional edge-case coverage for cgebak_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_matrix_unchanged_c(const float _Complex *actual, const float _Complex *expected, int count,
                                      const char *label) {
    for (int index = 0; index < count; index++) {
        char message_real[128];
        char message_imag[128];
        snprintf(message_real, sizeof(message_real), "%s[%d] real", label, index);
        snprintf(message_imag, sizeof(message_imag), "%s[%d] imag", label, index);
        ASSERT_EQ_FLT(__real__ expected[index], __real__ actual[index], 0.0F, message_real);
        ASSERT_EQ_FLT(__imag__ expected[index], __imag__ actual[index], 0.0F, message_imag);
    }
}

static void assert_guard_rows_unchanged_c(const float _Complex *actual, const float _Complex *expected, int ldv, int n,
                                          int m, const char *label) {
    for (int col = 0; col < m; col++) {
        for (int row = n; row < ldv; row++) {
            char message_real[128];
            char message_imag[128];
            int index = row + (col * ldv);
            snprintf(message_real, sizeof(message_real), "%s guard (%d,%d) real", label, row, col);
            snprintf(message_imag, sizeof(message_imag), "%s guard (%d,%d) imag", label, row, col);
            ASSERT_EQ_FLT(__real__ expected[index], __real__ actual[index], 0.0F, message_real);
            ASSERT_EQ_FLT(__imag__ expected[index], __imag__ actual[index], 0.0F, message_imag);
        }
    }
}

static void test_cgebak_basic_v2(void) {
    TEST_SUITE("cgebak_ basic v2");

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
        float _Complex v[12] = {
            (1.0F + 1.0F * _Complex_I), (2.0F + 0.5F * _Complex_I), (4.0F + 2.0F * _Complex_I),
            (8.0F + 1.0F * _Complex_I), (101.0F + 0.0F * _Complex_I), (102.0F + 0.0F * _Complex_I),
            (3.0F + 1.0F * _Complex_I), (6.0F + 3.0F * _Complex_I), (9.0F + 6.0F * _Complex_I),
            (12.0F + 2.0F * _Complex_I), (103.0F + 0.0F * _Complex_I), (104.0F + 0.0F * _Complex_I),
        };
        float _Complex expected[12];

        memcpy(expected, v, sizeof(v));
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "cgebak_ right-side subset range non-unit leading dimension info");
        ASSERT_EQ_FLT(1.0F, __real__ v[0], 1.0e-6F, "cgebak_ right-side subset range row0 col0 real unchanged");
        ASSERT_EQ_FLT(1.0F, __imag__ v[0], 1.0e-6F, "cgebak_ right-side subset range row0 col0 imag unchanged");
        ASSERT_EQ_FLT(4.0F, __real__ v[1], 1.0e-6F, "cgebak_ right-side subset range row1 col0 real scaled");
        ASSERT_EQ_FLT(1.0F, __imag__ v[1], 1.0e-6F, "cgebak_ right-side subset range row1 col0 imag scaled");
        ASSERT_EQ_FLT(2.0F, __real__ v[2], 1.0e-6F, "cgebak_ right-side subset range row2 col0 real scaled");
        ASSERT_EQ_FLT(1.0F, __imag__ v[2], 1.0e-6F, "cgebak_ right-side subset range row2 col0 imag scaled");
        ASSERT_EQ_FLT(12.0F, __real__ v[7], 1.0e-6F, "cgebak_ right-side subset range row1 col1 real scaled");
        ASSERT_EQ_FLT(6.0F, __imag__ v[7], 1.0e-6F, "cgebak_ right-side subset range row1 col1 imag scaled");
        ASSERT_EQ_FLT(4.5F, __real__ v[8], 1.0e-6F, "cgebak_ right-side subset range row2 col1 real scaled");
        ASSERT_EQ_FLT(3.0F, __imag__ v[8], 1.0e-6F, "cgebak_ right-side subset range row2 col1 imag scaled");
        assert_guard_rows_unchanged_c(v, expected, ldv, n, m,
                                      "cgebak_ right-side subset range non-unit leading dimension");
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
        float _Complex v[5] = {
            (5.0F + 1.0F * _Complex_I),
            (8.0F + 4.0F * _Complex_I),
            (1.0F + 0.5F * _Complex_I),
            (7.0F + 2.0F * _Complex_I),
            (200.0F + 0.0F * _Complex_I),
        };
        float _Complex expected[5];

        memcpy(expected, v, sizeof(v));
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "cgebak_ left-side subset range non-unit leading dimension info");
        ASSERT_EQ_FLT(5.0F, __real__ v[0], 1.0e-6F, "cgebak_ left-side subset range row0 real unchanged");
        ASSERT_EQ_FLT(1.0F, __imag__ v[0], 1.0e-6F, "cgebak_ left-side subset range row0 imag unchanged");
        ASSERT_EQ_FLT(2.0F, __real__ v[1], 1.0e-6F, "cgebak_ left-side subset range row1 real divided");
        ASSERT_EQ_FLT(1.0F, __imag__ v[1], 1.0e-6F, "cgebak_ left-side subset range row1 imag divided");
        ASSERT_EQ_FLT(2.0F, __real__ v[2], 1.0e-6F, "cgebak_ left-side subset range row2 real divided");
        ASSERT_EQ_FLT(1.0F, __imag__ v[2], 1.0e-6F, "cgebak_ left-side subset range row2 imag divided");
        assert_guard_rows_unchanged_c(v, expected, ldv, n, m,
                                      "cgebak_ left-side subset range non-unit leading dimension");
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
        float _Complex v[10] = {
            (1.0F + 1.0F * _Complex_I), (2.0F + 2.0F * _Complex_I), (3.0F + 3.0F * _Complex_I),
            (91.0F + 0.0F * _Complex_I), (92.0F + 0.0F * _Complex_I),
            (4.0F + 4.0F * _Complex_I), (5.0F + 5.0F * _Complex_I), (6.0F + 6.0F * _Complex_I),
            (93.0F + 0.0F * _Complex_I), (94.0F + 0.0F * _Complex_I),
        };
        float _Complex expected[10];

        memcpy(expected, v, sizeof(v));
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "cgebak_ job=N subset range non-unit leading dimension info");
        assert_matrix_unchanged_c(v, expected, 10, "cgebak_ job=N subset range non-unit leading dimension");
    }
}

int main(void) {
    srand(42);
    test_cgebak_basic_v2();
    print_test_summary("cgebak_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}