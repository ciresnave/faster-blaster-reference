/* Tests for zladiv_ */
#include "../test_common.h"

extern void zladiv_(double *x_re, double *x_im, double *y_re, double *y_im, double *res_re, double *res_im);

static void test_zladiv_regular_case(void) {
    TEST_SUITE("zladiv_ regular case");
    TEST_CASE("Computes (1 + 2i) / (3 + 4i)");
    {
        double x_re = 1.0;
        double x_im = 2.0;
        double y_re = 3.0;
        double y_im = 4.0;
        double res_re = 0.0;
        double res_im = 0.0;

        zladiv_(&x_re, &x_im, &y_re, &y_im, &res_re, &res_im);

        ASSERT_EQ_DBL(res_re, 0.44, 1.0e-15, "real part");
        ASSERT_EQ_DBL(res_im, 0.08, 1.0e-15, "imag part");
    }
}

static void test_zladiv_imag_dominant_branch(void) {
    TEST_SUITE("zladiv_ imag-dominant branch");
    TEST_CASE("Handles denominator with larger imaginary magnitude");
    {
        double x_re = 2.0;
        double x_im = 3.0;
        double y_re = 1.0;
        double y_im = 5.0;
        double res_re = 0.0;
        double res_im = 0.0;
        double _Complex expected = __builtin_complex(2.0, 3.0) / __builtin_complex(1.0, 5.0);

        zladiv_(&x_re, &x_im, &y_re, &y_im, &res_re, &res_im);

        ASSERT_EQ_DBL(res_re, creal(expected), 1.0e-15, "real part");
        ASSERT_EQ_DBL(res_im, cimag(expected), 1.0e-15, "imag part");
    }
}

static void test_zladiv_large_scaling_case(void) {
    TEST_SUITE("zladiv_ scaling");
    TEST_CASE("Avoids overflow for large equal numerator and denominator");
    {
        double x_re = 1.0e200;
        double x_im = 1.0e200;
        double y_re = 1.0e200;
        double y_im = 1.0e200;
        double res_re = -1.0;
        double res_im = -1.0;

        zladiv_(&x_re, &x_im, &y_re, &y_im, &res_re, &res_im);

        ASSERT_EQ_DBL(res_re, 1.0, 1.0e-12, "real part");
        ASSERT_EQ_DBL(res_im, 0.0, 1.0e-12, "imag part");
    }
}

static void test_zladiv_zero_denominator(void) {
    TEST_SUITE("zladiv_ zero denominator");
    TEST_CASE("Returns zero when dividing by zero");
    {
        double x_re = 7.0;
        double x_im = -2.0;
        double y_re = 0.0;
        double y_im = 0.0;
        double res_re = 5.0;
        double res_im = 6.0;

        zladiv_(&x_re, &x_im, &y_re, &y_im, &res_re, &res_im);

        ASSERT_EQ_DBL(res_re, 0.0, 0.0, "real part zeroed");
        ASSERT_EQ_DBL(res_im, 0.0, 0.0, "imag part zeroed");
    }
}

int main(void) {
    srand(42);
    test_zladiv_regular_case();
    test_zladiv_imag_dominant_branch();
    test_zladiv_large_scaling_case();
    test_zladiv_zero_denominator();
    print_test_summary("zladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
