/* Tests for dsterf_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void dsterf_(const int *n, double *d, double *e, int *info);

static void assert_spectrum_double(const double *actual, const double *expected, int n, double tol, const char *label) {
    for (int i = 0; i < n; i++) {
        char msg[128];
        snprintf(msg, sizeof(msg), "%s eigenvalue %d", label, i);
        ASSERT_EQ_DBL(actual[i], expected[i], tol, msg);
    }
}

static void assert_zero_offdiag_double(const double *e, int n, double tol, const char *label) {
    for (int i = 0; i < n - 1; i++) {
        char msg[128];
        snprintf(msg, sizeof(msg), "%s off-diagonal %d zeroed", label, i);
        ASSERT_EQ_DBL(e[i], 0.0, tol, msg);
    }
}

static void test_dsterf_basic(void) {
    TEST_SUITE("dsterf_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -3;
        double d[1] = {0.0};
        double e[1] = {0.0};
        int info = 0;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, -1, "dsterf_ rejects negative n");
    }

    TEST_CASE("n=0 quick return");
    {
        int n = 0;
        double d[1] = {7.0};
        double e[1] = {9.0};
        int info = -1;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "dsterf_ n=0 info");
        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "dsterf_ n=0 leaves d unchanged");
        ASSERT_EQ_DBL(e[0], 9.0, 0.0, "dsterf_ n=0 leaves e unchanged");
    }

    TEST_CASE("n=1 returns the single eigenvalue");
    {
        int n = 1;
        double d[1] = {4.25};
        double e[1] = {123.0};
        int info = -1;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "dsterf_ n=1 info");
        ASSERT_EQ_DBL(d[0], 4.25, 1.0E-12, "dsterf_ n=1 eigenvalue");
    }

    TEST_CASE("Diagonal tridiagonal matrix is sorted");
    {
        int n = 4;
        double d[4] = {3.0, -1.0, 2.0, 2.0};
        double e[3] = {0.0, 0.0, 0.0};
        double expected[4] = {-1.0, 2.0, 2.0, 3.0};
        int info = -1;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "dsterf_ diagonal matrix info");
        assert_spectrum_double(d, expected, 4, 1.0E-12, "dsterf_ diagonal matrix");
        assert_zero_offdiag_double(e, 4, 1.0E-12, "dsterf_ diagonal matrix");
    }

    TEST_CASE("2x2 tridiagonal matrix matches analytic eigenvalues");
    {
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double root5 = sqrt(5.0);
        double expected[2] = {0.5 * (5.0 - root5), 0.5 * (5.0 + root5)};
        int info = -1;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "dsterf_ 2x2 info");
        assert_spectrum_double(d, expected, 2, 1.0E-12, "dsterf_ 2x2 matrix");
        assert_zero_offdiag_double(e, 2, 1.0E-12, "dsterf_ 2x2 matrix");
    }

    TEST_CASE("3x3 Toeplitz tridiagonal matrix matches known spectrum");
    {
        int n = 3;
        double d[3] = {2.0, 2.0, 2.0};
        double e[2] = {1.0, 1.0};
        double expected[3] = {0.5857864376269049, 2.0, 3.4142135623730951};
        int info = -1;

        dsterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "dsterf_ 3x3 info");
        assert_spectrum_double(d, expected, 3, 1.0E-12, "dsterf_ 3x3 matrix");
        assert_zero_offdiag_double(e, 3, 1.0E-12, "dsterf_ 3x3 matrix");
    }
}

int main(void) {
    srand(42);
    test_dsterf_basic();
    print_test_summary("dsterf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
