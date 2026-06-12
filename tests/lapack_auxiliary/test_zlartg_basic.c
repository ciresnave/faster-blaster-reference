#include "../test_common.h"

extern void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                    double _Complex *r);

static double _Complex fb_test_complex(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_zlartg_residual(double _Complex f, double _Complex g, double cs, double _Complex sn, double *real_part,
                               double *imag_part) {
    const double f_real = creal(f);
    const double f_imag = cimag(f);
    const double g_real = creal(g);
    const double g_imag = cimag(g);
    const double sn_real = creal(sn);
    const double sn_imag = cimag(sn);

    *real_part = -((sn_real * f_real) + (sn_imag * f_imag)) + (cs * g_real);
    *imag_part = -((sn_real * f_imag) - (sn_imag * f_real)) + (cs * g_imag);
}

static void test_zlartg_basic(void) {
    TEST_SUITE("zlartg_ basic");
    TEST_CASE("Matches the real-input 3-4-5 rotation");
    {
        double _Complex f = fb_test_complex(3.0, 0.0);
        double _Complex g = fb_test_complex(4.0, 0.0);
        double cs = 0.0;
        double _Complex sn = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);
        double unit_norm;
        double residual_real;
        double residual_imag;

        zlartg_(&f, &g, &cs, &sn, &r);

        unit_norm = (cs * cs) + (creal(sn) * creal(sn)) + (cimag(sn) * cimag(sn));
        fb_zlartg_residual(f, g, cs, sn, &residual_real, &residual_imag);

        ASSERT_EQ_DBL(cs, 0.6, 1.0E-12, "zlartg cosine");
        ASSERT_EQ_DBL((double)__real__ sn, 0.8, 1.0E-12, "zlartg sine real part");
        ASSERT_EQ_DBL(cabs(r), 5.0, 1.0E-12, "zlartg radius magnitude");
        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "zlartg unit norm");
        ASSERT_EQ_DBL(residual_real, 0.0, 1.0E-12, "zlartg annihilation real");
        ASSERT_EQ_DBL(residual_imag, 0.0, 1.0E-12, "zlartg annihilation imag");
    }

    TEST_CASE("Returns real positive r when f is zero");
    {
        double _Complex f = fb_test_complex(0.0, 0.0);
        double _Complex g = fb_test_complex(3.0, -4.0);
        double cs = 0.0;
        double _Complex sn = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);

        zlartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_DBL(cs, 0.0, 1.0E-12, "zlartg f=0 cosine");
        ASSERT_EQ_DBL(creal(sn), 0.6, 1.0E-12, "zlartg f=0 sine real");
        ASSERT_EQ_DBL(cimag(sn), 0.8, 1.0E-12, "zlartg f=0 sine imag");
        ASSERT_EQ_DBL(creal(r), 5.0, 1.0E-12, "zlartg f=0 r real");
        ASSERT_EQ_DBL(cimag(r), 0.0, 1.0E-12, "zlartg f=0 r imag");
    }

    TEST_CASE("Matches LAPACK identities for general complex inputs");
    {
        double _Complex f = fb_test_complex(3.0, 4.0);
        double _Complex g = fb_test_complex(1.0, -2.0);
        double cs = 0.0;
        double _Complex sn = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);
        double unit_norm;
        double residual_real;
        double residual_imag;
        double _Complex expected_r;
        double f_abs;
        double g_abs;
        double expected_norm;

        zlartg_(&f, &g, &cs, &sn, &r);

        f_abs = cabs(f);
        g_abs = cabs(g);
        expected_norm = sqrt((f_abs * f_abs) + (g_abs * g_abs));
        unit_norm = (cs * cs) + (creal(sn) * creal(sn)) + (cimag(sn) * cimag(sn));
        fb_zlartg_residual(f, g, cs, sn, &residual_real, &residual_imag);
        expected_r = fb_test_complex((creal(f) / f_abs) * expected_norm, (cimag(f) / f_abs) * expected_norm);

        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "zlartg general unit norm");
        ASSERT_EQ_DBL(residual_real, 0.0, 1.0E-12, "zlartg general annihilation real");
        ASSERT_EQ_DBL(residual_imag, 0.0, 1.0E-12, "zlartg general annihilation imag");
        ASSERT_EQ_DBL(creal(r), creal(expected_r), 1.0E-12, "zlartg general r real");
        ASSERT_EQ_DBL(cimag(r), cimag(expected_r), 1.0E-12, "zlartg general r imag");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        double _Complex f = fb_test_complex(3.0e200, 4.0e200);
        double _Complex g = fb_test_complex(-5.0e200, 12.0e200);
        double cs = 0.0;
        double _Complex sn = fb_test_complex(0.0, 0.0);
        double _Complex r = fb_test_complex(0.0, 0.0);
        double unit_norm;
        double residual_real;
        double residual_imag;

        zlartg_(&f, &g, &cs, &sn, &r);

        unit_norm = (cs * cs) + (creal(sn) * creal(sn)) + (cimag(sn) * cimag(sn));
        fb_zlartg_residual(f, g, cs, sn, &residual_real, &residual_imag);

        ASSERT_TRUE(isfinite(cs), "zlartg scaled cosine finite");
        ASSERT_TRUE(isfinite(creal(sn)) && isfinite(cimag(sn)), "zlartg scaled sine finite");
        ASSERT_TRUE(isfinite(creal(r)) && isfinite(cimag(r)), "zlartg scaled r finite");
        ASSERT_EQ_DBL(unit_norm, 1.0, 1.0E-12, "zlartg scaled unit norm");
        ASSERT_EQ_DBL(residual_real, 0.0, 1.0E186, "zlartg scaled annihilation real");
        ASSERT_EQ_DBL(residual_imag, 0.0, 1.0E186, "zlartg scaled annihilation imag");
    }
}

int main(void) {
    srand(42);
    test_zlartg_basic();
    print_test_summary("zlartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
