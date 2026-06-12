/* Additional edge-case coverage for zgebal_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static double _Complex make_complexd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void assert_complex_equal_d(double _Complex actual, double _Complex expected, double tolerance, const char *label) {
    char real_message[128];
    char imag_message[128];

    snprintf(real_message, sizeof(real_message), "%s real", label);
    snprintf(imag_message, sizeof(imag_message), "%s imag", label);
    ASSERT_EQ_DBL(creal(expected), creal(actual), tolerance, real_message);
    ASSERT_EQ_DBL(cimag(expected), cimag(actual), tolerance, imag_message);
}

static void assert_complex_array_unchanged_d(const double _Complex *actual, const double _Complex *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        assert_complex_equal_d(actual[index], expected[index], 0.0, message);
    }
}

static void assert_guard_rows_unchanged_z(const double _Complex *actual, const double _Complex *expected, int lda, int n, const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < lda; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            assert_complex_equal_d(actual[row + (col * lda)], expected[row + (col * lda)], 0.0, message);
        }
    }
}

static void test_zgebal_basic_v2(void) {
    TEST_SUITE("zgebal_ basic v2");

    TEST_CASE("offset non-unit leading dimension with job=N preserves guard rows");
    {
        char job = 'N';
        int n = 3;
        int lda = 5;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double _Complex a[15] = {
            make_complexd(1.0, 0.5), make_complexd(4.0, -0.5), make_complexd(7.0, 1.5), make_complexd(71.0, 0.25),
            make_complexd(72.0, -0.25), make_complexd(2.0, -1.0), make_complexd(5.0, 0.75), make_complexd(8.0, -1.5),
            make_complexd(73.0, 0.5), make_complexd(74.0, -0.5), make_complexd(3.0, 1.25), make_complexd(6.0, -1.25),
            make_complexd(9.0, 0.125), make_complexd(75.0, 0.75), make_complexd(76.0, -0.75),
        };
        double _Complex expected[15];
        double scale[3] = {-1.0, -1.0, -1.0};

        memcpy(expected, a, sizeof(a));
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "zgebal_ offset non-unit leading dimension job=N info");
        ASSERT_EQ_INT(1, ilo, "zgebal_ offset non-unit leading dimension job=N ilo");
        ASSERT_EQ_INT(3, ihi, "zgebal_ offset non-unit leading dimension job=N ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "zgebal_ offset non-unit leading dimension job=N scale0");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "zgebal_ offset non-unit leading dimension job=N scale1");
        ASSERT_EQ_DBL(1.0, scale[2], 1.0e-12, "zgebal_ offset non-unit leading dimension job=N scale2");
        assert_complex_array_unchanged_d(a, expected, 15, "zgebal_ offset non-unit leading dimension job=N matrix");
    }

    TEST_CASE("offset non-unit leading dimension with job=S rescales active block");
    {
        char job = 'S';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double _Complex a[8] = {
            make_complexd(1.0, 0.0), make_complexd(0.0, 0.001), make_complexd(81.0, 0.25), make_complexd(82.0, -0.25),
            make_complexd(0.0, 1000.0), make_complexd(1.0, 0.0), make_complexd(83.0, 0.5), make_complexd(84.0, -0.5),
        };
        double _Complex expected[8];
        double scale[2] = {0.0, 0.0};

        memcpy(expected, a, sizeof(a));
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "zgebal_ offset non-unit leading dimension job=S info");
        ASSERT_EQ_INT(1, ilo, "zgebal_ offset non-unit leading dimension job=S ilo");
        ASSERT_EQ_INT(2, ihi, "zgebal_ offset non-unit leading dimension job=S ihi");
        ASSERT_TRUE((fabs(scale[0] - 1.0) > 1.0e-12) || (fabs(scale[1] - 1.0) > 1.0e-12),
                    "zgebal_ offset non-unit leading dimension job=S nontrivial scaling");
        ASSERT_TRUE(isfinite(creal(a[0])) && isfinite(cimag(a[0])) && isfinite(creal(a[4])) && isfinite(cimag(a[4])),
                    "zgebal_ offset non-unit leading dimension job=S finite active block");
        assert_guard_rows_unchanged_z(a, expected, lda, n, "zgebal_ offset non-unit leading dimension job=S");
    }

    TEST_CASE("lowercase job=b with offset non-unit leading dimension keeps diagonal matrix unchanged");
    {
        char job = 'b';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        double _Complex a[8] = {
            make_complexd(42.0, 7.0), make_complexd(0.0, 0.0), make_complexd(91.0, 0.25), make_complexd(92.0, -0.25),
            make_complexd(0.0, 0.0), make_complexd(21.0, -3.0), make_complexd(93.0, 0.5), make_complexd(94.0, -0.5),
        };
        double _Complex expected[8];
        double scale[2] = {0.0, 0.0};

        memcpy(expected, a, sizeof(a));
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "zgebal_ lowercase offset non-unit leading dimension info");
        ASSERT_EQ_INT(1, ilo, "zgebal_ lowercase offset non-unit leading dimension ilo");
        ASSERT_EQ_INT(2, ihi, "zgebal_ lowercase offset non-unit leading dimension ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "zgebal_ lowercase offset non-unit leading dimension scale0");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "zgebal_ lowercase offset non-unit leading dimension scale1");
        assert_complex_array_unchanged_d(a, expected, 8, "zgebal_ lowercase offset non-unit leading dimension matrix");
    }
}

int main(void) {
    srand(42);
    test_zgebal_basic_v2();
    print_test_summary("zgebal_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
