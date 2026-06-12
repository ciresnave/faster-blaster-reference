/* Test for claesy_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void claesy_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1, float _Complex *rt2,
                    float _Complex *evscal, float _Complex *cs1, float _Complex *sn1);

static float _Complex make_complex(float re, float im) {
    float _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void test_claesy_basic(void) {
    TEST_SUITE("claesy_ basic");

    TEST_CASE("Diagonal matrix returns eigenvalues sorted by magnitude");
    {
        float _Complex a = make_complex(1.0f, 0.0f);
        float _Complex b = make_complex(0.0f, 0.0f);
        float _Complex c = make_complex(3.0f, 0.0f);
        float _Complex rt1 = make_complex(0.0f, 0.0f);
        float _Complex rt2 = make_complex(0.0f, 0.0f);
        float _Complex evscal = make_complex(-7.0f, 9.0f);
        float _Complex cs1 = make_complex(0.0f, 0.0f);
        float _Complex sn1 = make_complex(0.0f, 0.0f);

        claesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        ASSERT_EQ_FLT(crealf(rt1), 3.0f, 1.0e-5f, "rt1 real");
        ASSERT_EQ_FLT(cimagf(rt1), 0.0f, 1.0e-5f, "rt1 imag");
        ASSERT_EQ_FLT(crealf(rt2), 1.0f, 1.0e-5f, "rt2 real");
        ASSERT_EQ_FLT(cimagf(rt2), 0.0f, 1.0e-5f, "rt2 imag");
        ASSERT_EQ_FLT(crealf(cs1), 0.0f, 1.0e-5f, "cs1 real");
        ASSERT_EQ_FLT(cimagf(cs1), 0.0f, 1.0e-5f, "cs1 imag");
        ASSERT_EQ_FLT(crealf(sn1), 1.0f, 1.0e-5f, "sn1 real");
        ASSERT_EQ_FLT(cimagf(sn1), 0.0f, 1.0e-5f, "sn1 imag");
    }

    TEST_CASE("Off-diagonal symmetric matrix satisfies eigen identities");
    {
        float _Complex a = make_complex(1.0f, 0.0f);
        float _Complex b = make_complex(2.0f, 0.0f);
        float _Complex c = make_complex(3.0f, 0.0f);
        float _Complex rt1 = make_complex(0.0f, 0.0f);
        float _Complex rt2 = make_complex(0.0f, 0.0f);
        float _Complex evscal = make_complex(0.0f, 0.0f);
        float _Complex cs1 = make_complex(0.0f, 0.0f);
        float _Complex sn1 = make_complex(0.0f, 0.0f);
        float _Complex trace;
        float _Complex determinant;
        float _Complex residual0;
        float _Complex residual1;
        float _Complex norm;

        claesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        trace = rt1 + rt2;
        determinant = rt1 * rt2;
        residual0 = a * cs1 + b * sn1 - rt1 * cs1;
        residual1 = b * cs1 + c * sn1 - rt1 * sn1;
        norm = cs1 * cs1 + sn1 * sn1;

        ASSERT_TRUE(cabsf(rt1) >= cabsf(rt2), "rt1 has greater magnitude");
        ASSERT_EQ_FLT(crealf(trace), 4.0f, 1.0e-4f, "trace real");
        ASSERT_EQ_FLT(cimagf(trace), 0.0f, 1.0e-4f, "trace imag");
        ASSERT_EQ_FLT(crealf(determinant), -1.0f, 1.0e-4f, "determinant real");
        ASSERT_EQ_FLT(cimagf(determinant), 0.0f, 1.0e-4f, "determinant imag");
        ASSERT_EQ_FLT(cabsf(residual0), 0.0f, 1.0e-4f, "eigenvector residual row 0");
        ASSERT_EQ_FLT(cabsf(residual1), 0.0f, 1.0e-4f, "eigenvector residual row 1");
        ASSERT_EQ_FLT(crealf(norm), 1.0f, 1.0e-4f, "normalized eigenvector real");
        ASSERT_EQ_FLT(cimagf(norm), 0.0f, 1.0e-4f, "normalized eigenvector imag");
        ASSERT_EQ_FLT(crealf(evscal), crealf(cs1), 1.0e-5f, "evscal real");
        ASSERT_EQ_FLT(cimagf(evscal), cimagf(cs1), 1.0e-5f, "evscal imag");
    }
}

int main(void) {
    srand(42);
    test_claesy_basic();
    print_test_summary("claesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
