/* Tests for dladiv_ */
#include "../test_common.h"
#include <float.h>

extern void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q);

static void test_dladiv_real_dominant_branch(void) {
    TEST_SUITE("dladiv_ basic");
    TEST_CASE("Computes a real-dominant denominator case");
    {
        double a = 2.0;
        double b = 3.0;
        double c = 5.0;
        double d = 1.0;
        double p = 0.0;
        double q = 0.0;

        dladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_DBL(p, 0.5, 1.0e-15, "real part");
        ASSERT_EQ_DBL(q, 0.5, 1.0e-15, "imag part");
    }
}

static void test_dladiv_imag_dominant_branch(void) {
    TEST_CASE("Handles denominator with larger imaginary magnitude");
    {
        double a = 2.0;
        double b = 3.0;
        double c = 1.0;
        double d = 5.0;
        double p = 0.0;
        double q = 0.0;

        dladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_DBL(p, 17.0 / 26.0, 1.0e-15, "real part");
        ASSERT_EQ_DBL(q, -7.0 / 26.0, 1.0e-15, "imag part");
    }
}

static void test_dladiv_large_scaling_case(void) {
    TEST_CASE("Avoids overflow for large equal numerator and denominator");
    {
        double a = DBL_MAX / 4.0;
        double b = DBL_MAX / 4.0;
        double c = DBL_MAX / 4.0;
        double d = DBL_MAX / 4.0;
        double p = -1.0;
        double q = -1.0;

        dladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_DBL(p, 1.0, 1.0e-12, "real part");
        ASSERT_EQ_DBL(q, 0.0, 1.0e-12, "imag part");
    }
}

static void test_dladiv_tiny_scaling_case(void) {
    TEST_CASE("Avoids underflow for tiny equal numerator and denominator");
    {
        double a = DBL_TRUE_MIN * 8.0;
        double b = DBL_TRUE_MIN * 8.0;
        double c = DBL_TRUE_MIN * 8.0;
        double d = DBL_TRUE_MIN * 8.0;
        double p = -1.0;
        double q = -1.0;

        dladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_DBL(p, 1.0, 1.0e-12, "real part");
        ASSERT_EQ_DBL(q, 0.0, 1.0e-12, "imag part");
    }
}

int main(void) {
    srand(42);
    test_dladiv_real_dominant_branch();
    test_dladiv_imag_dominant_branch();
    test_dladiv_large_scaling_case();
    test_dladiv_tiny_scaling_case();
    print_test_summary("dladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
