/* Test for slasv2_ */
#include "../test_common.h"
#include <math.h>

extern void slasv2_(float *f, float *g, float *h,
                    float *ssmin, float *ssmax,
                    float *snr, float *csr, float *sn, float *cs);

static void expected_singular_values_f(float f, float g, float h, float *ssmin_abs, float *ssmax_abs) {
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
    *ssmax_abs = (float)sqrtl(0.5L * (trace + root));
    *ssmin_abs = (float)sqrtl(fmaxl(0.0L, 0.5L * (trace - root)));
}

static void validate_svd_f(float f, float g, float h, float ssmin, float ssmax, float snr, float csr, float sn,
                           float cs, float tol) {
    float left_norm = (cs * cs) + (sn * sn);
    float right_norm = (csr * csr) + (snr * snr);
    float b00 = cs * f;
    float b01 = (cs * g) + (sn * h);
    float b10 = -sn * f;
    float b11 = (-sn * g) + (cs * h);
    float c00 = (b00 * csr) + (b01 * snr);
    float c01 = (-b00 * snr) + (b01 * csr);
    float c10 = (b10 * csr) + (b11 * snr);
    float c11 = (-b10 * snr) + (b11 * csr);

    ASSERT_EQ_FLT(left_norm, 1.0F, tol, "slasv2_ left rotation normalized");
    ASSERT_EQ_FLT(right_norm, 1.0F, tol, "slasv2_ right rotation normalized");
    ASSERT_EQ_FLT(c00, ssmax, tol, "slasv2_ top-left equals ssmax");
    ASSERT_EQ_FLT(c11, ssmin, tol, "slasv2_ bottom-right equals ssmin");
    ASSERT_EQ_FLT(c01, 0.0F, tol, "slasv2_ upper-right eliminated");
    ASSERT_EQ_FLT(c10, 0.0F, tol, "slasv2_ lower-left eliminated");
    ASSERT_TRUE((fabsf(ssmax) + tol) >= fabsf(ssmin), "slasv2_ abs(ssmax) >= abs(ssmin)");
}

static void test_slasv2_basic(void) {
    TEST_SUITE("slasv2_ basic");

    TEST_CASE("Zero matrix returns zero singular values");
    {
        float f = 0.0F;
        float g = 0.0F;
        float h = 0.0F;
        float ssmin = -1.0F;
        float ssmax = -1.0F;
        float snr = -1.0F;
        float csr = -1.0F;
        float sn = -1.0F;
        float cs = -1.0F;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_EQ_FLT(ssmin, 0.0F, 0.0F, "slasv2_ zero matrix ssmin");
        ASSERT_EQ_FLT(ssmax, 0.0F, 0.0F, "slasv2_ zero matrix ssmax");
        ASSERT_EQ_FLT(cs, 1.0F, 0.0F, "slasv2_ zero matrix left cosine");
        ASSERT_EQ_FLT(sn, 0.0F, 0.0F, "slasv2_ zero matrix left sine");
        ASSERT_EQ_FLT(csr, 1.0F, 0.0F, "slasv2_ zero matrix right cosine");
        ASSERT_EQ_FLT(snr, 0.0F, 0.0F, "slasv2_ zero matrix right sine");
    }

    TEST_CASE("Diagonal with swap branch");
    {
        float f = 1.0F;
        float g = 0.0F;
        float h = 2.0F;
        float ssmin;
        float ssmax;
        float snr;
        float csr;
        float sn;
        float cs;
        float expected_min;
        float expected_max;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_f(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_FLT(fabsf(ssmin), expected_min, 1.0e-5F, "slasv2_ diagonal abs(ssmin)");
        ASSERT_EQ_FLT(fabsf(ssmax), expected_max, 1.0e-5F, "slasv2_ diagonal abs(ssmax)");
        validate_svd_f(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-5F);
    }

    TEST_CASE("General triangular matrix");
    {
        float f = 3.0F;
        float g = 4.0F;
        float h = 5.0F;
        float ssmin;
        float ssmax;
        float snr;
        float csr;
        float sn;
        float cs;
        float expected_min;
        float expected_max;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_f(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_FLT(fabsf(ssmin), expected_min, 1.0e-4F, "slasv2_ general abs(ssmin)");
        ASSERT_EQ_FLT(fabsf(ssmax), expected_max, 1.0e-4F, "slasv2_ general abs(ssmax)");
        validate_svd_f(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-4F);
    }

    TEST_CASE("G-dominant branch stays finite");
    {
        float f = 1.0e-3F;
        float g = 1.0e8F;
        float h = 2.0F;
        float ssmin;
        float ssmax;
        float snr;
        float csr;
        float sn;
        float cs;
        float expected_min;
        float expected_max;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_f(f, g, h, &expected_min, &expected_max);

        ASSERT_TRUE(isfinite(ssmin) && isfinite(ssmax), "slasv2_ g-dominant singular values finite");
        ASSERT_EQ_FLT(fabsf(ssmin), expected_min, 1.0e-2F, "slasv2_ g-dominant abs(ssmin)");
        ASSERT_EQ_FLT(fabsf(ssmax), expected_max, 1.0e-2F, "slasv2_ g-dominant abs(ssmax)");
        validate_svd_f(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-2F);
    }

    TEST_CASE("Infinite dominant diagonal stays well formed");
    {
        float f = INFINITY;
        float g = 1.0F;
        float h = 2.0F;
        float ssmin = 0.0F;
        float ssmax = 0.0F;
        float snr = 0.0F;
        float csr = 0.0F;
        float sn = 0.0F;
        float cs = 0.0F;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_TRUE(isinf(ssmax), "slasv2_ infinite dominant ssmax");
        ASSERT_TRUE(isfinite(ssmin), "slasv2_ infinite dominant ssmin finite");
        ASSERT_EQ_FLT((cs * cs) + (sn * sn), 1.0F, 1.0e-4F, "slasv2_ infinite left rotation normalized");
        ASSERT_EQ_FLT((csr * csr) + (snr * snr), 1.0F, 1.0e-4F, "slasv2_ infinite right rotation normalized");
    }

    TEST_CASE("Negative signs preserved in decomposition");
    {
        float f = -3.0F;
        float g = 4.0F;
        float h = -5.0F;
        float ssmin;
        float ssmax;
        float snr;
        float csr;
        float sn;
        float cs;
        float expected_min;
        float expected_max;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);
        expected_singular_values_f(f, g, h, &expected_min, &expected_max);

        ASSERT_EQ_FLT(fabsf(ssmin), expected_min, 1.0e-4F, "slasv2_ signed abs(ssmin)");
        ASSERT_EQ_FLT(fabsf(ssmax), expected_max, 1.0e-4F, "slasv2_ signed abs(ssmax)");
        validate_svd_f(f, g, h, ssmin, ssmax, snr, csr, sn, cs, 1.0e-4F);
    }

    TEST_CASE("Input and output aliasing");
    {
        float input_f = 3.0F;
        float input_g = -2.0F;
        float input_h = 7.0F;
        float f_storage = input_f;
        float g_storage = input_g;
        float h_storage = input_h;
        float snr;
        float csr;
        float sn;
        float cs;
        float expected_min;
        float expected_max;

        slasv2_(&f_storage, &g_storage, &h_storage, &f_storage, &h_storage, &snr, &csr, &sn, &cs);
        expected_singular_values_f(input_f, input_g, input_h, &expected_min, &expected_max);

        ASSERT_EQ_FLT(fabsf(f_storage), expected_min, 1.0e-4F, "slasv2_ aliased abs(ssmin)");
        ASSERT_EQ_FLT(fabsf(h_storage), expected_max, 1.0e-4F, "slasv2_ aliased abs(ssmax)");
        validate_svd_f(input_f, input_g, input_h, f_storage, h_storage, snr, csr, sn, cs, 1.0e-4F);
    }
}

int main(void) {
    srand(42);
    test_slasv2_basic();
    print_test_summary("slasv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
