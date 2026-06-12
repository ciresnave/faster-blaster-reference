/* Test for zlaesy_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zlaesy_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1,
                    double _Complex *rt2, double _Complex *evscal, double _Complex *cs1, double _Complex *sn1);

static double _Complex make_complex(double re, double im) {
    double _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void test_zlaesy_basic(void) {
    TEST_SUITE("zlaesy_ basic");

    TEST_CASE("Diagonal matrix returns eigenvalues sorted by magnitude");
    {
        double _Complex a = make_complex(1.0, 0.0);
        double _Complex b = make_complex(0.0, 0.0);
        double _Complex c = make_complex(3.0, 0.0);
        double _Complex rt1 = make_complex(0.0, 0.0);
        double _Complex rt2 = make_complex(0.0, 0.0);
        double _Complex evscal = make_complex(-7.0, 9.0);
        double _Complex cs1 = make_complex(0.0, 0.0);
        double _Complex sn1 = make_complex(0.0, 0.0);

        zlaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        ASSERT_EQ_DBL(creal(rt1), 3.0, 1.0e-12, "rt1 real");
        ASSERT_EQ_DBL(cimag(rt1), 0.0, 1.0e-12, "rt1 imag");
        ASSERT_EQ_DBL(creal(rt2), 1.0, 1.0e-12, "rt2 real");
        ASSERT_EQ_DBL(cimag(rt2), 0.0, 1.0e-12, "rt2 imag");
        ASSERT_EQ_DBL(creal(cs1), 0.0, 1.0e-12, "cs1 real");
        ASSERT_EQ_DBL(cimag(cs1), 0.0, 1.0e-12, "cs1 imag");
        ASSERT_EQ_DBL(creal(sn1), 1.0, 1.0e-12, "sn1 real");
        ASSERT_EQ_DBL(cimag(sn1), 0.0, 1.0e-12, "sn1 imag");
    }

    TEST_CASE("Off-diagonal symmetric matrix satisfies eigen identities");
    {
        double _Complex a = make_complex(1.0, 0.0);
        double _Complex b = make_complex(2.0, 0.0);
        double _Complex c = make_complex(3.0, 0.0);
        double _Complex rt1 = make_complex(0.0, 0.0);
        double _Complex rt2 = make_complex(0.0, 0.0);
        double _Complex evscal = make_complex(0.0, 0.0);
        double _Complex cs1 = make_complex(0.0, 0.0);
        double _Complex sn1 = make_complex(0.0, 0.0);
        double _Complex trace;
        double _Complex determinant;
        double _Complex residual0;
        double _Complex residual1;
        double _Complex norm;

        zlaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        trace = rt1 + rt2;
        determinant = rt1 * rt2;
        residual0 = a * cs1 + b * sn1 - rt1 * cs1;
        residual1 = b * cs1 + c * sn1 - rt1 * sn1;
        norm = cs1 * cs1 + sn1 * sn1;

        ASSERT_TRUE(cabs(rt1) >= cabs(rt2), "rt1 has greater magnitude");
        ASSERT_EQ_DBL(creal(trace), 4.0, 1.0e-12, "trace real");
        ASSERT_EQ_DBL(cimag(trace), 0.0, 1.0e-12, "trace imag");
        ASSERT_EQ_DBL(creal(determinant), -1.0, 1.0e-12, "determinant real");
        ASSERT_EQ_DBL(cimag(determinant), 0.0, 1.0e-12, "determinant imag");
        ASSERT_EQ_DBL(cabs(residual0), 0.0, 1.0e-12, "eigenvector residual row 0");
        ASSERT_EQ_DBL(cabs(residual1), 0.0, 1.0e-12, "eigenvector residual row 1");
        ASSERT_EQ_DBL(creal(norm), 1.0, 1.0e-12, "normalized eigenvector real");
        ASSERT_EQ_DBL(cimag(norm), 0.0, 1.0e-12, "normalized eigenvector imag");
        ASSERT_EQ_DBL(creal(evscal), creal(cs1), 1.0e-12, "evscal real");
        ASSERT_EQ_DBL(cimag(evscal), cimag(cs1), 1.0e-12, "evscal imag");
    }
}

int main(void) {
    srand(42);
    test_zlaesy_basic();
    print_test_summary("zlaesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
