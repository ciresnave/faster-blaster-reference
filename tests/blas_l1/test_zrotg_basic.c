/* Individual test for zrotg_ (double complex Givens rotation parameter generation) */
#include "../test_common.h"
#include <stdio.h>

extern void zrotg_(double _Complex *a, double _Complex *b, double *c, double _Complex *s);

static double _Complex make_zrotg_complex(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_zrotg_basic(void) {
    TEST_SUITE("zrotg_ basic");

    {
        TEST_CASE("zrotg(a=3+4i, b=0): identity rotation preserves a and sets s=0");
        double _Complex a = make_zrotg_complex(3.0, 4.0);
        double _Complex b = make_zrotg_complex(0.0, 0.0);
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);
        ASSERT_EQ_DBL(c, 1.0, 1.0e-12, "zrotg identity c");
        ASSERT_EQ_DBL(creal(s), 0.0, 1.0e-12, "zrotg identity s.real");
        ASSERT_EQ_DBL(cimag(s), 0.0, 1.0e-12, "zrotg identity s.imag");
        ASSERT_EQ_DBL(creal(a), 3.0, 1.0e-12, "zrotg identity a.real");
        ASSERT_EQ_DBL(cimag(a), 4.0, 1.0e-12, "zrotg identity a.imag");
    }

    {
        TEST_CASE("zrotg(a=3, b=4): classic 3-4-5 rotation");
        double _Complex a = make_zrotg_complex(3.0, 0.0);
        double _Complex b = make_zrotg_complex(4.0, 0.0);
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);
        ASSERT_EQ_DBL(c, 0.6, 1.0e-12, "zrotg real c");
        ASSERT_EQ_DBL(creal(s), 0.8, 1.0e-12, "zrotg real s.real");
        ASSERT_EQ_DBL(cimag(s), 0.0, 1.0e-12, "zrotg real s.imag");
        ASSERT_EQ_DBL(creal(a), 5.0, 1.0e-12, "zrotg real a.real");
        ASSERT_EQ_DBL(cimag(a), 0.0, 1.0e-12, "zrotg real a.imag");
    }

    {
        TEST_CASE("zrotg(a=0, b=3-4i): zero-a branch returns |b| and conjugated phase in s");
        double _Complex a = make_zrotg_complex(0.0, 0.0);
        double _Complex b = make_zrotg_complex(3.0, -4.0);
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);
        ASSERT_EQ_DBL(c, 0.0, 1.0e-12, "zrotg zero-a c");
        ASSERT_EQ_DBL(creal(s), 0.6, 1.0e-12, "zrotg zero-a s.real");
        ASSERT_EQ_DBL(cimag(s), 0.8, 1.0e-12, "zrotg zero-a s.imag");
        ASSERT_EQ_DBL(creal(a), 5.0, 1.0e-12, "zrotg zero-a a.real");
        ASSERT_EQ_DBL(cimag(a), 0.0, 1.0e-12, "zrotg zero-a a.imag");
    }

    {
        TEST_CASE("zrotg general complex inputs annihilate the second component");
        double _Complex a = make_zrotg_complex(1.0, 2.0);
        double _Complex b = make_zrotg_complex(3.0, -4.0);
        const double _Complex original_a = a;
        const double _Complex original_b = b;
        double c;
        double _Complex s;
        zrotg_(&a, &b, &c, &s);

        double _Complex rotated_first = (c * original_a) + (s * original_b);
        double _Complex rotated_second = (c * original_b) - (conj(s) * original_a);
        double s_abs_sq = (creal(s) * creal(s)) + (cimag(s) * cimag(s));

        ASSERT_EQ_DBL(creal(rotated_first), creal(a), 1.0e-12, "zrotg general r.real");
        ASSERT_EQ_DBL(cimag(rotated_first), cimag(a), 1.0e-12, "zrotg general r.imag");
        ASSERT_EQ_DBL(creal(rotated_second), 0.0, 1.0e-12, "zrotg general zero.real");
        ASSERT_EQ_DBL(cimag(rotated_second), 0.0, 1.0e-12, "zrotg general zero.imag");
        ASSERT_EQ_DBL((c * c) + s_abs_sq, 1.0, 1.0e-12, "zrotg general normalization");
    }
}

int main(void) {
    srand(42);
    test_zrotg_basic();
    print_test_summary("zrotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
