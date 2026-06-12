/* Additional edge-case coverage for sgebd2_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_guard_rows_unchanged_f(const float *actual, const float *expected, int lda, int active_rows, int cols,
                                          const char *prefix) {
    for (int col = 0; col < cols; ++col) {
        for (int row = active_rows; row < lda; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s guard row %d col %d", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * lda)], 0.0F, label);
        }
    }
}

static void assert_array_unchanged_f(const float *actual, const float *expected, int count, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        ASSERT_EQ_FLT(actual[i], expected[i], 0.0F, label);
    }
}

static void test_sgebd2_basic_v2(void) {
    TEST_SUITE("sgebd2_ basic v2");

    TEST_CASE("wide bidiagonal with leading-dimension guard rows stays bidiagonal");
    {
        int m = 2;
        int n = 3;
        int lda = 4;
        float a[12] = {4.0F, 0.0F, 81.0F, 82.0F, 1.0F, 3.0F, 83.0F, 84.0F, 0.0F, 2.0F, 85.0F, 86.0F};
        float expected[12];
        float d[2] = {-1.0F, -1.0F};
        float e[2] = {-2.0F, -2.0F};
        float tauq[2] = {9.0F, 9.0F};
        float taup[2] = {8.0F, 8.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "sgebd2_ wide bidiagonal info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "sgebd2_ wide bidiagonal d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "sgebd2_ wide bidiagonal d1");
        ASSERT_EQ_FLT(e[0], 1.0F, 1.0e-6F, "sgebd2_ wide bidiagonal e0");
        ASSERT_EQ_FLT(e[1], 2.0F, 1.0e-6F, "sgebd2_ wide bidiagonal e1");
        ASSERT_EQ_FLT(tauq[0], 0.0F, 1.0e-6F, "sgebd2_ wide bidiagonal tauq0");
        ASSERT_EQ_FLT(tauq[1], 0.0F, 1.0e-6F, "sgebd2_ wide bidiagonal tauq1");
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "sgebd2_ wide bidiagonal taup0");
        ASSERT_EQ_FLT(taup[1], 0.0F, 1.0e-6F, "sgebd2_ wide bidiagonal taup1");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-6F, "sgebd2_ wide bidiagonal a00");
        ASSERT_EQ_FLT(a[5], 3.0F, 1.0e-6F, "sgebd2_ wide bidiagonal a11");
        ASSERT_EQ_FLT(a[4], 1.0F, 1.0e-6F, "sgebd2_ wide bidiagonal a01");
        ASSERT_EQ_FLT(a[9], 2.0F, 1.0e-6F, "sgebd2_ wide bidiagonal a12");
        assert_guard_rows_unchanged_f(a, expected, lda, m, n, "sgebd2_ wide bidiagonal");
    }

    TEST_CASE("tall matrix with offset non-unit leading dimension preserves guard rows");
    {
        int m = 3;
        int n = 2;
        int lda = 5;
        float a[10] = {1.0F, 3.0F, 5.0F, 71.0F, 72.0F, 2.0F, 4.0F, 6.0F, 73.0F, 74.0F};
        float expected[10];
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tauq[2] = {0.0F, 0.0F};
        float taup[2] = {0.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "sgebd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabsf(d[0]) > 1.0e-6F, "sgebd2_ offset non-unit leading dimension d0 nonzero");
        ASSERT_TRUE(fabsf(d[1]) > 1.0e-6F, "sgebd2_ offset non-unit leading dimension d1 nonzero");
        ASSERT_TRUE(fabsf(e[0]) > 1.0e-6F, "sgebd2_ offset non-unit leading dimension e0 nonzero");
        ASSERT_TRUE(fabsf(tauq[0]) > 1.0e-6F, "sgebd2_ offset non-unit leading dimension tauq0 nonzero");
        assert_guard_rows_unchanged_f(a, expected, lda, m, n, "sgebd2_ offset non-unit leading dimension");
    }

    TEST_CASE("m=0 quick return leaves outputs unchanged");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        float a[3] = {7.0F, 8.0F, 9.0F};
        float expected_a[3];
        float d[1] = {11.0F};
        float expected_d[1];
        float e[1] = {12.0F};
        float expected_e[1];
        float tauq[1] = {13.0F};
        float expected_tauq[1];
        float taup[1] = {14.0F};
        float expected_taup[1];
        float work[1] = {15.0F};
        float expected_work[1];
        int info = -1;

        memcpy(expected_a, a, sizeof(a));
        memcpy(expected_d, d, sizeof(d));
        memcpy(expected_e, e, sizeof(e));
        memcpy(expected_tauq, tauq, sizeof(tauq));
        memcpy(expected_taup, taup, sizeof(taup));
        memcpy(expected_work, work, sizeof(work));
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "sgebd2_ m=0 info");
        assert_array_unchanged_f(a, expected_a, 3, "sgebd2_ m=0 a");
        assert_array_unchanged_f(d, expected_d, 1, "sgebd2_ m=0 d");
        assert_array_unchanged_f(e, expected_e, 1, "sgebd2_ m=0 e");
        assert_array_unchanged_f(tauq, expected_tauq, 1, "sgebd2_ m=0 tauq");
        assert_array_unchanged_f(taup, expected_taup, 1, "sgebd2_ m=0 taup");
        assert_array_unchanged_f(work, expected_work, 1, "sgebd2_ m=0 work");
    }

    TEST_CASE("single-column reduction keeps e unchanged and clears taup");
    {
        int m = 3;
        int n = 1;
        int lda = 4;
        float a[4] = {2.0F, -1.0F, 3.0F, 77.0F};
        float expected[4];
        float d[1] = {0.0F};
        float e[1] = {33.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {44.0F};
        float work[1] = {0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "sgebd2_ single column info");
        ASSERT_TRUE(fabsf(d[0]) > 1.0e-6F, "sgebd2_ single column d0 nonzero");
        ASSERT_TRUE(fabsf(tauq[0]) > 1.0e-6F, "sgebd2_ single column tauq0 nonzero");
        ASSERT_EQ_FLT(e[0], 33.0F, 0.0F, "sgebd2_ single column e unchanged");
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "sgebd2_ single column taup0");
        assert_guard_rows_unchanged_f(a, expected, lda, m, n, "sgebd2_ single column");
    }
}

int main(void) {
    srand(42);
    test_sgebd2_basic_v2();
    print_test_summary("sgebd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

