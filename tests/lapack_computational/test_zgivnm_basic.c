/* Deterministic tests for zgivnm_. */
#include "../test_common.h"

extern void zgivnm_(double _Complex *a, double _Complex *b, double *c, double _Complex *s, double _Complex *r);

static double _Complex fb_test_complex(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_zgivnm_residual(double _Complex f, double _Complex g, double c, double _Complex s, double *real_part,
                               double *imag_part) {
    const double f_real = creal(f);
    const double f_imag = cimag(f);
    const double g_real = creal(g);
    const double g_imag = cimag(g);
    const double s_real = creal(s);
    const double s_imag = cimag(s);

    *real_part = -((s_real * f_real) + (s_imag * f_imag)) + (c * g_real);
    *imag_part = -((s_real * f_imag) - (s_imag * f_real)) + (c * g_imag);
}

static void test_zgivnm_basic(void) {
    TEST_SUITE("zgivnm_ basic");

    TEST_CASE("Returns identity rotation when g is zero");
    {
        double _Complex a = fb_test_complex(3.0, 0.0);
        double _Complex b = fb_test_complex(0.0, 0.0);
        double c = 0.0;
        double _Complex s = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);

        zgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_DBL(c, 1.0, 1.0E-12, "zgivnm g=0 cosine");
        ASSERT_EQ_DBL(creal(s), 0.0, 1.0E-12, "zgivnm g=0 sine real");
        ASSERT_EQ_DBL(cimag(s), 0.0, 1.0E-12, "zgivnm g=0 sine imag");
        ASSERT_EQ_DBL(creal(r), 3.0, 1.0E-12, "zgivnm g=0 radius real");
        ASSERT_EQ_DBL(cimag(r), 0.0, 1.0E-12, "zgivnm g=0 radius imag");
    }

    TEST_CASE("Returns real positive radius when f is zero");
    {
        double _Complex a = fb_test_complex(0.0, 0.0);
        double _Complex b = fb_test_complex(3.0, -4.0);
        double c = 0.0;
        double _Complex s = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);

        zgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_DBL(c, 0.0, 1.0E-12, "zgivnm f=0 cosine");
        ASSERT_EQ_DBL(creal(s), 0.6, 1.0E-12, "zgivnm f=0 sine real");
        ASSERT_EQ_DBL(cimag(s), 0.8, 1.0E-12, "zgivnm f=0 sine imag");
        ASSERT_EQ_DBL(creal(r), 5.0, 1.0E-12, "zgivnm f=0 radius real");
        ASSERT_EQ_DBL(cimag(r), 0.0, 1.0E-12, "zgivnm f=0 radius imag");
    }

    TEST_CASE("Matches complex Givens identities for general inputs");
    {
        double _Complex a = fb_test_complex(3.0, 4.0);
        double _Complex b = fb_test_complex(1.0, -2.0);
        double c = 0.0;
        double _Complex s = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);
        double residual_real;
        double residual_imag;
        double unit_norm;

        zgivnm_(&a, &b, &c, &s, &r);

        fb_zgivnm_residual(a, b, c, s, &residual_real, &residual_imag);
        unit_norm = (c * c) + (creal(s) * creal(s)) + (cimag(s) * cimag(s));

        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "zgivnm unit norm");
        ASSERT_EQ_DBL(residual_real, 0.0, 1.0E-12, "zgivnm annihilation real");
        ASSERT_EQ_DBL(residual_imag, 0.0, 1.0E-12, "zgivnm annihilation imag");
        ASSERT_TRUE(isfinite(creal(r)) && isfinite(cimag(r)), "zgivnm radius finite");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        double _Complex a = fb_test_complex(3.0E200, 4.0E200);
        double _Complex b = fb_test_complex(-5.0E200, 12.0E200);
        double c = 0.0;
        double _Complex s = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);
        double residual_real;
        double residual_imag;
        double unit_norm;

        zgivnm_(&a, &b, &c, &s, &r);

        fb_zgivnm_residual(a, b, c, s, &residual_real, &residual_imag);
        unit_norm = (c * c) + (creal(s) * creal(s)) + (cimag(s) * cimag(s));

        ASSERT_TRUE(isfinite(c), "zgivnm scaled cosine finite");
        ASSERT_TRUE(isfinite(creal(s)) && isfinite(cimag(s)), "zgivnm scaled sine finite");
        ASSERT_TRUE(isfinite(creal(r)) && isfinite(cimag(r)), "zgivnm scaled radius finite");
        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "zgivnm scaled unit norm");
        ASSERT_EQ_DBL(residual_real, 0.0, 1.0E186, "zgivnm scaled annihilation real");
        ASSERT_EQ_DBL(residual_imag, 0.0, 1.0E186, "zgivnm scaled annihilation imag");
    }
}

int main(void) {
    srand(42);
    test_zgivnm_basic();
    print_test_summary("zgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
