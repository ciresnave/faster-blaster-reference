/* Test for dlasv2_ */
#include "../test_common.h"
#include <math.h>

extern void dlasv2_(double *f, double *g, double *h,
                    double *ssmin, double *ssmax,
                    double *snr, double *csr, double *sn, double *cs);

static void expected_singular_values_d(double f, double g, double h, double *ssmin_abs, double *ssmax_abs) {
    long double f_value = (long double)f;
    long double g_value = (long double)g;
    long double h_value = (long double)h;
    long double trace = (f_value * f_value) + (g_value * g_value) + (h_value * h_value);
    long double determinant = (f_value * h_value) * (f_value * h_value);
    long double discriminant = (trace * trace) - (4.0L * determinant);
    long double root;

    if (discriminant < 0.0L) {
        discriminant = 0.0L;
    }

    root = sqrtl(discriminant);
    *ssmax_abs = (double)sqrtl(0.5L * (trace + root));
    *ssmin_abs = (double)sqrtl(fmaxl(0.0L, 0.5L * (trace - root)));
}

static void validate_svd_d(double f, double g, double h, double ssmin, double ssmax, double snr, double csr, double sn,
                           double cs, double tol) {
    double left_norm = (cs * cs) + (sn * sn);
    double right_norm = (csr * csr) + (snr * snr);
    double b00 = cs * f;
    double b01 = (cs * g) + (sn * h);
    double b10 = -sn * f;
    double b11 = (-sn * g) + (cs * h);
    double c00 = (b00 * csr) + (b01 * snr);
    double c01 = (-b00 * snr) + (b01 * csr);
    double c10 = (b10 * csr) + (b11 * snr);
    double c11 = (-b10 * snr) + (b11 * csr);

    ASSERT_EQ_DBL(left_norm, 1.0, tol, "dlasv2_ left rotation normalized");
    ASSERT_EQ_DBL(right_norm, 1.0, tol, "dlasv2_ right rotation normalized");
    ASSERT_EQ_DBL(c00, ssmax, tol, "dlasv2_ top-left equals ssmax");
    ASSERT_EQ_DBL(c11, ssmin, tol, "dlasv2_ bottom-right equals ssmin");
    ASSERT_EQ_DBL(c01, 0.0, tol, "dlasv2_ upper-right eliminated");
    ASSERT_EQ_DBL(c10, 0.0, tol, "dlasv2_ lower-left eliminated");
    ASSERT_TRUE((fabs(ssmax) + tol) >= fabs(ssmin), "dlasv2_ abs(ssmax) >= abs(ssmin)");
}

static void test_dlasv2_basic(void) {
    TEST_SUITE("dlasv2_ basic");

    TEST_CASE("Zero matrix returns zero singular values");
    {
        double f = 0.0;
        double g = 0.0;
        double h = 0.0;
        double ssmin = -1.0;
        double ssmax = -1.0;
        double snr = -1.0;
        double csr = -1.0;
        double sn = -1.0;
        double cs = -1.0;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_EQ_DBL(ssmin, 0.0, 0.0, "dlasv2_ zero matrix ssmin");
        ASSERT_EQ_DBL(ssmax, 0.0, 0.0, "dlasv2_ zero matrix ssmax");
        ASSERT_EQ_DBL(cs, 1.0, 0.0, "dlasv2_ zero matrix left cosine");
        ASSERT_EQ_DBL(sn, 0.0, 0.0, "dlasv2_ zero matrix left sine");
        ASSERT_EQ_DBL(csr, 1.0, 0.0, "dlasv2_ zero matrix right cosine");
        ASSERT_EQ_DBL(snr, 0.0, 0.0, "dlasv2_ zero matrix right sine");
    }

    TEST_CASE("Diagonal with swap branch");
    {
        double f = 1.0;
        double g = 0.0;
        double h = 2.0;
        double ssmin;
        double ssmax;
        double snr;
        double csr;
        double sn;
        double cs;
        double expected_min;
        double expected_max;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_d(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_DBL(fabs(ssmin), expected_min, 1.0e-12, "dlasv2_ diagonal abs(ssmin)");
        ASSERT_EQ_DBL(fabs(ssmax), expected_max, 1.0e-12, "dlasv2_ diagonal abs(ssmax)");
        validate_svd_d(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-12);
    }

    TEST_CASE("General triangular matrix");
    {
        double f = 3.0;
        double g = 4.0;
        double h = 5.0;
        double ssmin;
        double ssmax;
        double snr;
        double csr;
        double sn;
        double cs;
        double expected_min;
        double expected_max;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_d(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_DBL(fabs(ssmin), expected_min, 1.0e-12, "dlasv2_ general abs(ssmin)");
        ASSERT_EQ_DBL(fabs(ssmax), expected_max, 1.0e-12, "dlasv2_ general abs(ssmax)");
        validate_svd_d(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-12);
    }

    TEST_CASE("G-dominant branch stays finite");
    {
        double f = 1.0e-6;
        double g = 1.0e200;
        double h = 2.0;
        double ssmin;
        double ssmax;
        double snr;
        double csr;
        double sn;
        double cs;
        double expected_min;
        double expected_max;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_d(f, g, h, &expected_min, &expected_max);

        ASSERT_TRUE(isfinite(ssmin) && isfinite(ssmax), "dlasv2_ g-dominant singular values finite");
        ASSERT_EQ_DBL(fabs(ssmin), expected_min, 1.0e-12, "dlasv2_ g-dominant abs(ssmin)");
        ASSERT_EQ_DBL(fabs(ssmax), expected_max, 1.0e-12, "dlasv2_ g-dominant abs(ssmax)");
        validate_svd_d(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-12);
    }

    TEST_CASE("Infinite dominant diagonal stays well formed");
    {
        double f = INFINITY;
        double g = 1.0;
        double h = 2.0;
        double ssmin = 0.0;
        double ssmax = 0.0;
        double snr = 0.0;
        double csr = 0.0;
        double sn = 0.0;
        double cs = 0.0;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_TRUE(isinf(ssmax), "dlasv2_ infinite dominant ssmax");
        ASSERT_TRUE(isfinite(ssmin), "dlasv2_ infinite dominant ssmin finite");
        ASSERT_EQ_DBL((cs * cs) + (sn * sn), 1.0, 1.0e-12, "dlasv2_ infinite left rotation normalized");
        ASSERT_EQ_DBL((csr * csr) + (snr * snr), 1.0, 1.0e-12, "dlasv2_ infinite right rotation normalized");
    }

    TEST_CASE("Negative signs preserved in decomposition");
    {
        double f = -3.0;
        double g = 4.0;
        double h = -5.0;
        double ssmin;
        double ssmax;
        double snr;
        double csr;
        double sn;
        double cs;
        double expected_min;
        double expected_max;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_d(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_DBL(fabs(ssmin), expected_min, 1.0e-12, "dlasv2_ signed abs(ssmin)");
        ASSERT_EQ_DBL(fabs(ssmax), expected_max, 1.0e-12, "dlasv2_ signed abs(ssmax)");
        validate_svd_d(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-12);
    }

    TEST_CASE("Input and output aliasing");
    {
        double input_f = 3.0;
        double input_g = -2.0;
        double input_h = 7.0;
        double f_storage = input_f;
        double g_storage = input_g;
        double h_storage = input_h;
        double snr;
        double csr;
        double sn;
        double cs;
        double expected_min;
        double expected_max;

        dlasv2_(&f_storage, &g_storage, &h_storage, &f_storage, &h_storage, &snr, &csr, &sn, &cs);
        expected_singular_values_d(input_f, input_g, input_h, &expected_min, &expected_max);

        ASSERT_EQ_DBL(fabs(f_storage), expected_min, 1.0e-12, "dlasv2_ aliased abs(ssmin)");
        ASSERT_EQ_DBL(fabs(h_storage), expected_max, 1.0e-12, "dlasv2_ aliased abs(ssmax)");
        validate_svd_d(input_f, input_g, input_h, f_storage, h_storage, snr, csr, sn, cs, 1.0e-12);
    }
}

int main(void) {
    srand(42);
    test_dlasv2_basic();
    print_test_summary("dlasv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
