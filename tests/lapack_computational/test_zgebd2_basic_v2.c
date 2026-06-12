/* Additional edge-case coverage for zgebd2_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define REALPARTD(c) (((double *)&(c))[0])
#define IMAGPARTD(c) (((double *)&(c))[1])

static double _Complex make_complexd(double real, double imag) {
    double _Complex value = 0.0;
    REALPARTD(value) = real;
    IMAGPARTD(value) = imag;
    return value;
}

static void assert_complexd_equal(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(REALPARTD(actual), REALPARTD(expected), tol, real_label);
    ASSERT_EQ_DBL(IMAGPARTD(actual), IMAGPARTD(expected), tol, imag_label);
}

static void assert_guard_rows_unchanged_z(const double _Complex *actual, const double _Complex *expected, int lda,
                                          int active_rows, int cols, const char *prefix) {
    for (int col = 0; col < cols; ++col) {
        for (int row = active_rows; row < lda; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s guard row %d col %d", prefix, row, col);
            assert_complexd_equal(actual[row + (col * lda)], expected[row + (col * lda)], 0.0, label);
        }
    }
}

static void assert_complex_array_unchanged_z(const double _Complex *actual, const double _Complex *expected, int count,
                                             const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        assert_complexd_equal(actual[i], expected[i], 0.0, label);
    }
}

static void assert_double_array_unchanged(const double *actual, const double *expected, int count, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        ASSERT_EQ_DBL(actual[i], expected[i], 0.0, label);
    }
}

static void test_zgebd2_basic_v2(void) {
    TEST_SUITE("zgebd2_ basic v2");

    TEST_CASE("wide bidiagonal with leading-dimension guard rows stays bidiagonal");
    {
        int m = 2;
        int n = 3;
        int lda = 4;
        double _Complex a[12] = {
            make_complexd(4.0, 0.0), make_complexd(0.0, 0.0), make_complexd(81.0, 1.0), make_complexd(82.0, -1.0),
            make_complexd(1.0, 0.0), make_complexd(3.0, 0.0), make_complexd(83.0, 1.5), make_complexd(84.0, -1.5),
            make_complexd(0.0, 0.0), make_complexd(2.0, 0.0), make_complexd(85.0, 2.0), make_complexd(86.0, -2.0)
        };
        double _Complex expected[12];
        double d[2] = {-1.0, -1.0};
        double e[2] = {-2.0, -2.0};
        double _Complex tauq[2] = {make_complexd(9.0, 1.0), make_complexd(9.0, -1.0)};
        double _Complex taup[2] = {make_complexd(8.0, 1.0), make_complexd(8.0, -1.0)};
        double _Complex work[3] = {0.0, 0.0, 0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "zgebd2_ wide bidiagonal info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "zgebd2_ wide bidiagonal d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "zgebd2_ wide bidiagonal d1");
        ASSERT_EQ_DBL(e[0], 1.0, 1.0e-12, "zgebd2_ wide bidiagonal e0");
        ASSERT_EQ_DBL(e[1], 2.0, 1.0e-12, "zgebd2_ wide bidiagonal e1");
        ASSERT_EQ_DBL(REALPARTD(tauq[0]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal tauq0 real");
        ASSERT_EQ_DBL(IMAGPARTD(tauq[0]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal tauq0 imag");
        ASSERT_EQ_DBL(REALPARTD(tauq[1]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal tauq1 real");
        ASSERT_EQ_DBL(IMAGPARTD(tauq[1]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal tauq1 imag");
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal taup0 real");
        ASSERT_EQ_DBL(IMAGPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal taup0 imag");
        ASSERT_EQ_DBL(REALPARTD(taup[1]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal taup1 real");
        ASSERT_EQ_DBL(IMAGPARTD(taup[1]), 0.0, 1.0e-12, "zgebd2_ wide bidiagonal taup1 imag");
        assert_guard_rows_unchanged_z(a, expected, lda, m, n, "zgebd2_ wide bidiagonal");
    }

    TEST_CASE("tall matrix with offset non-unit leading dimension preserves guard rows");
    {
        int m = 3;
        int n = 2;
        int lda = 5;
        double _Complex a[10] = {
            make_complexd(1.0, 0.5), make_complexd(3.0, -1.0), make_complexd(5.0, 2.0), make_complexd(71.0, 1.0),
            make_complexd(72.0, -1.0), make_complexd(2.0, -0.25), make_complexd(4.0, 1.5), make_complexd(6.0, -2.0),
            make_complexd(73.0, 1.25), make_complexd(74.0, -1.25)
        };
        double _Complex expected[10];
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tauq[2] = {0.0, 0.0};
        double _Complex taup[2] = {0.0, 0.0};
        double _Complex work[2] = {0.0, 0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "zgebd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabs(d[0]) > 1.0e-12, "zgebd2_ offset non-unit leading dimension d0 nonzero");
        ASSERT_TRUE(fabs(d[1]) > 1.0e-12, "zgebd2_ offset non-unit leading dimension d1 nonzero");
        ASSERT_TRUE(fabs(e[0]) > 1.0e-12, "zgebd2_ offset non-unit leading dimension e0 nonzero");
        ASSERT_TRUE((fabs(REALPARTD(tauq[0])) + fabs(IMAGPARTD(tauq[0]))) > 1.0e-12,
                    "zgebd2_ offset non-unit leading dimension tauq0 nonzero");
        assert_guard_rows_unchanged_z(a, expected, lda, m, n, "zgebd2_ offset non-unit leading dimension");
    }

    TEST_CASE("m=0 quick return leaves outputs unchanged");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        double _Complex a[3] = {make_complexd(7.0, 1.0), make_complexd(8.0, -1.0), make_complexd(9.0, 0.5)};
        double _Complex expected_a[3];
        double d[1] = {11.0};
        double expected_d[1];
        double e[1] = {12.0};
        double expected_e[1];
        double _Complex tauq[1] = {make_complexd(13.0, 1.0)};
        double _Complex expected_tauq[1];
        double _Complex taup[1] = {make_complexd(14.0, -1.0)};
        double _Complex expected_taup[1];
        double _Complex work[1] = {make_complexd(15.0, 0.25)};
        double _Complex expected_work[1];
        int info = -1;

        memcpy(expected_a, a, sizeof(a));
        memcpy(expected_d, d, sizeof(d));
        memcpy(expected_e, e, sizeof(e));
        memcpy(expected_tauq, tauq, sizeof(tauq));
        memcpy(expected_taup, taup, sizeof(taup));
        memcpy(expected_work, work, sizeof(work));
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "zgebd2_ m=0 info");
        assert_complex_array_unchanged_z(a, expected_a, 3, "zgebd2_ m=0 a");
        assert_double_array_unchanged(d, expected_d, 1, "zgebd2_ m=0 d");
        assert_double_array_unchanged(e, expected_e, 1, "zgebd2_ m=0 e");
        assert_complex_array_unchanged_z(tauq, expected_tauq, 1, "zgebd2_ m=0 tauq");
        assert_complex_array_unchanged_z(taup, expected_taup, 1, "zgebd2_ m=0 taup");
        assert_complex_array_unchanged_z(work, expected_work, 1, "zgebd2_ m=0 work");
    }

    TEST_CASE("single-column reduction keeps e unchanged and clears taup");
    {
        int m = 3;
        int n = 1;
        int lda = 4;
        double _Complex a[4] = {make_complexd(2.0, 1.0), make_complexd(-1.0, 0.5), make_complexd(3.0, -2.0),
                                make_complexd(77.0, 1.25)};
        double _Complex expected[4];
        double d[1] = {0.0};
        double e[1] = {33.0};
        double _Complex tauq[1] = {0.0};
        double _Complex taup[1] = {make_complexd(44.0, -1.0)};
        double _Complex work[1] = {0.0};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "zgebd2_ single column info");
        ASSERT_TRUE(fabs(d[0]) > 1.0e-12, "zgebd2_ single column d0 nonzero");
        ASSERT_TRUE((fabs(REALPARTD(tauq[0])) + fabs(IMAGPARTD(tauq[0]))) > 1.0e-12,
                    "zgebd2_ single column tauq0 nonzero");
        ASSERT_EQ_DBL(e[0], 33.0, 0.0, "zgebd2_ single column e unchanged");
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_ single column taup0 real");
        ASSERT_EQ_DBL(IMAGPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_ single column taup0 imag");
        assert_guard_rows_unchanged_z(a, expected, lda, m, n, "zgebd2_ single column");
    }
}

int main(void) {
    srand(42);
    test_zgebd2_basic_v2();
    print_test_summary("zgebd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTD
#undef IMAGPARTD
