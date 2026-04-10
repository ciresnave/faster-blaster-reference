/* Tests for ssterf_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void ssterf_(const int *n, float *d, float *e, int *info);

static void assert_spectrum_float(const float *actual, const float *expected, int n, float tol, const char *label) {
    for (int i = 0; i < n; i++) {
        char msg[128];
        snprintf(msg, sizeof(msg), "%s eigenvalue %d", label, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, msg);
    }
}

static void assert_zero_offdiag_float(const float *e, int n, float tol, const char *label) {
    for (int i = 0; i < n - 1; i++) {
        char msg[128];
        snprintf(msg, sizeof(msg), "%s off-diagonal %d zeroed", label, i);
        ASSERT_EQ_FLT(e[i], 0.0F, tol, msg);
    }
}

static void test_ssterf_basic(void) {
    TEST_SUITE("ssterf_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -3;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        int info = 0;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, -1, "ssterf_ rejects negative n");
    }

    TEST_CASE("n=0 quick return");
    {
        int n = 0;
        float d[1] = {7.0F};
        float e[1] = {9.0F};
        int info = -1;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "ssterf_ n=0 info");
        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "ssterf_ n=0 leaves d unchanged");
        ASSERT_EQ_FLT(e[0], 9.0F, 0.0F, "ssterf_ n=0 leaves e unchanged");
    }

    TEST_CASE("n=1 returns the single eigenvalue");
    {
        int n = 1;
        float d[1] = {4.25F};
        float e[1] = {123.0F};
        int info = -1;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "ssterf_ n=1 info");
        ASSERT_EQ_FLT(d[0], 4.25F, 1.0E-6F, "ssterf_ n=1 eigenvalue");
    }

    TEST_CASE("Diagonal tridiagonal matrix is sorted");
    {
        int n = 4;
        float d[4] = {3.0F, -1.0F, 2.0F, 2.0F};
        float e[3] = {0.0F, 0.0F, 0.0F};
        float expected[4] = {-1.0F, 2.0F, 2.0F, 3.0F};
        int info = -1;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "ssterf_ diagonal matrix info");
        assert_spectrum_float(d, expected, 4, 1.0E-5F, "ssterf_ diagonal matrix");
        assert_zero_offdiag_float(e, 4, 1.0E-6F, "ssterf_ diagonal matrix");
    }

    TEST_CASE("2x2 tridiagonal matrix matches analytic eigenvalues");
    {
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float root5 = sqrtf(5.0F);
        float expected[2] = {0.5F * (5.0F - root5), 0.5F * (5.0F + root5)};
        int info = -1;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "ssterf_ 2x2 info");
        assert_spectrum_float(d, expected, 2, 2.0E-5F, "ssterf_ 2x2 matrix");
        assert_zero_offdiag_float(e, 2, 1.0E-6F, "ssterf_ 2x2 matrix");
    }

    TEST_CASE("3x3 Toeplitz tridiagonal matrix matches known spectrum");
    {
        int n = 3;
        float d[3] = {2.0F, 2.0F, 2.0F};
        float e[2] = {1.0F, 1.0F};
        float expected[3] = {0.5857864376F, 2.0F, 3.4142135624F};
        int info = -1;

        ssterf_(&n, d, e, &info);
        ASSERT_EQ_INT(info, 0, "ssterf_ 3x3 info");
        assert_spectrum_float(d, expected, 3, 5.0E-5F, "ssterf_ 3x3 matrix");
        assert_zero_offdiag_float(e, 3, 1.0E-6F, "ssterf_ 3x3 matrix");
    }
}

int main(void) {
    srand(42);
    test_ssterf_basic();
    print_test_summary("ssterf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
