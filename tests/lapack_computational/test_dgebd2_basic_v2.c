/* Additional edge-case coverage for dgebd2_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_guard_rows_unchanged_d(const double *actual, const double *expected, int lda, int active_rows,
                                          int cols, const char *prefix) {
    for (int col = 0; col < cols; ++col) {
        for (int row = active_rows; row < lda; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s guard row %d col %d", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * lda)], expected[row + (col * lda)], 0.0, label);
        }
    }
}

static void assert_array_unchanged_d(const double *actual, const double *expected, int count, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        ASSERT_EQ_DBL(actual[i], expected[i], 0.0, label);
    }
}

static void test_dgebd2_basic_v2(void) {
    TEST_SUITE("dgebd2_ basic v2");

    TEST_CASE("wide bidiagonal with leading-dimension guard rows stays bidiagonal");
    {
        int m = 2;
        int n = 3;
        int lda = 4;
        double a[12] = {4.0, 0.0, 81.0, 82.0, 1.0, 3.0, 83.0, 84.0, 0.0, 2.0, 85.0, 86.0};
        double expected[12];
        double d[2] = {-1.0, -1.0};
        double e[2] = {-2.0, -2.0};
        double tauq[2] = {9.0, 9.0};
        double taup[2] = {8.0, 8.0};
        double work[3] = {0.0, 0.0, 0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "dgebd2_ wide bidiagonal info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dgebd2_ wide bidiagonal d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dgebd2_ wide bidiagonal d1");
        ASSERT_EQ_DBL(e[0], 1.0, 1.0e-12, "dgebd2_ wide bidiagonal e0");
        ASSERT_EQ_DBL(e[1], 2.0, 1.0e-12, "dgebd2_ wide bidiagonal e1");
        ASSERT_EQ_DBL(tauq[0], 0.0, 1.0e-12, "dgebd2_ wide bidiagonal tauq0");
        ASSERT_EQ_DBL(tauq[1], 0.0, 1.0e-12, "dgebd2_ wide bidiagonal tauq1");
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dgebd2_ wide bidiagonal taup0");
        ASSERT_EQ_DBL(taup[1], 0.0, 1.0e-12, "dgebd2_ wide bidiagonal taup1");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "dgebd2_ wide bidiagonal a00");
        ASSERT_EQ_DBL(a[5], 3.0, 1.0e-12, "dgebd2_ wide bidiagonal a11");
        ASSERT_EQ_DBL(a[4], 1.0, 1.0e-12, "dgebd2_ wide bidiagonal a01");
        ASSERT_EQ_DBL(a[9], 2.0, 1.0e-12, "dgebd2_ wide bidiagonal a12");
        assert_guard_rows_unchanged_d(a, expected, lda, m, n, "dgebd2_ wide bidiagonal");
    }

    TEST_CASE("tall matrix with offset non-unit leading dimension preserves guard rows");
    {
        int m = 3;
        int n = 2;
        int lda = 5;
        double a[10] = {1.0, 3.0, 5.0, 71.0, 72.0, 2.0, 4.0, 6.0, 73.0, 74.0};
        double expected[10];
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tauq[2] = {0.0, 0.0};
        double taup[2] = {0.0, 0.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "dgebd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabs(d[0]) > 1.0e-12, "dgebd2_ offset non-unit leading dimension d0 nonzero");
        ASSERT_TRUE(fabs(d[1]) > 1.0e-12, "dgebd2_ offset non-unit leading dimension d1 nonzero");
        ASSERT_TRUE(fabs(e[0]) > 1.0e-12, "dgebd2_ offset non-unit leading dimension e0 nonzero");
        ASSERT_TRUE(fabs(tauq[0]) > 1.0e-12, "dgebd2_ offset non-unit leading dimension tauq0 nonzero");
        assert_guard_rows_unchanged_d(a, expected, lda, m, n, "dgebd2_ offset non-unit leading dimension");
    }

    TEST_CASE("m=0 quick return leaves outputs unchanged");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        double a[3] = {7.0, 8.0, 9.0};
        double expected_a[3];
        double d[1] = {11.0};
        double expected_d[1];
        double e[1] = {12.0};
        double expected_e[1];
        double tauq[1] = {13.0};
        double expected_tauq[1];
        double taup[1] = {14.0};
        double expected_taup[1];
        double work[1] = {15.0};
        double expected_work[1];
        int info = -1;

        memcpy(expected_a, a, sizeof(a));
        memcpy(expected_d, d, sizeof(d));
        memcpy(expected_e, e, sizeof(e));
        memcpy(expected_tauq, tauq, sizeof(tauq));
        memcpy(expected_taup, taup, sizeof(taup));
        memcpy(expected_work, work, sizeof(work));
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "dgebd2_ m=0 info");
        assert_array_unchanged_d(a, expected_a, 3, "dgebd2_ m=0 a");
        assert_array_unchanged_d(d, expected_d, 1, "dgebd2_ m=0 d");
        assert_array_unchanged_d(e, expected_e, 1, "dgebd2_ m=0 e");
        assert_array_unchanged_d(tauq, expected_tauq, 1, "dgebd2_ m=0 tauq");
        assert_array_unchanged_d(taup, expected_taup, 1, "dgebd2_ m=0 taup");
        assert_array_unchanged_d(work, expected_work, 1, "dgebd2_ m=0 work");
    }

    TEST_CASE("single-column reduction keeps e unchanged and clears taup");
    {
        int m = 3;
        int n = 1;
        int lda = 4;
        double a[4] = {2.0, -1.0, 3.0, 77.0};
        double expected[4];
        double d[1] = {0.0};
        double e[1] = {33.0};
        double tauq[1] = {0.0};
        double taup[1] = {44.0};
        double work[1] = {0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "dgebd2_ single column info");
        ASSERT_TRUE(fabs(d[0]) > 1.0e-12, "dgebd2_ single column d0 nonzero");
        ASSERT_TRUE(fabs(tauq[0]) > 1.0e-12, "dgebd2_ single column tauq0 nonzero");
        ASSERT_EQ_DBL(e[0], 33.0, 0.0, "dgebd2_ single column e unchanged");
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dgebd2_ single column taup0");
        assert_guard_rows_unchanged_d(a, expected, lda, m, n, "dgebd2_ single column");
    }
}

int main(void) {
    srand(42);
    test_dgebd2_basic_v2();
    print_test_summary("dgebd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

