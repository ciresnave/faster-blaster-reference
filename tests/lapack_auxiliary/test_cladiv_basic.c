/* Tests for cladiv_ */
#include "../test_common.h"

extern void cladiv_(float _Complex *a, float _Complex *b, float _Complex *c);

static void test_cladiv_regular_case(void) {
    TEST_SUITE("cladiv_ regular case");
    TEST_CASE("Computes (1 + 2i) / (3 + 4i)");
    {
        float _Complex a = __builtin_complex(1.0F, 2.0F);
        float _Complex b = __builtin_complex(3.0F, 4.0F);
        float _Complex c = 0.0F;

        cladiv_(&a, &b, &c);

        ASSERT_EQ_FLT(crealf(c), 0.44F, 1.0e-6F, "real part");
        ASSERT_EQ_FLT(cimagf(c), 0.08F, 1.0e-6F, "imag part");
    }
}

static void test_cladiv_imag_dominant_branch(void) {
    TEST_SUITE("cladiv_ imag-dominant branch");
    TEST_CASE("Handles denominator with larger imaginary magnitude");
    {
        float _Complex a = __builtin_complex(2.0F, 3.0F);
        float _Complex b = __builtin_complex(1.0F, 5.0F);
        float _Complex c = 0.0F;
        float _Complex expected = a / b;

        cladiv_(&a, &b, &c);

        ASSERT_EQ_FLT(crealf(c), crealf(expected), 1.0e-6F, "real part");
        ASSERT_EQ_FLT(cimagf(c), cimagf(expected), 1.0e-6F, "imag part");
    }
}

static void test_cladiv_large_scaling_case(void) {
    TEST_SUITE("cladiv_ scaling");
    TEST_CASE("Avoids overflow for large equal numerator and denominator");
    {
        float _Complex a = __builtin_complex(1.0e20F, 1.0e20F);
        float _Complex b = __builtin_complex(1.0e20F, 1.0e20F);
        float _Complex c = 0.0F;

        cladiv_(&a, &b, &c);

        ASSERT_EQ_FLT(crealf(c), 1.0F, 1.0e-4F, "real part");
        ASSERT_EQ_FLT(cimagf(c), 0.0F, 1.0e-4F, "imag part");
    }
}

static void test_cladiv_zero_denominator(void) {
    TEST_SUITE("cladiv_ zero denominator");
    TEST_CASE("Returns zero when dividing by zero");
    {
        float _Complex a = __builtin_complex(7.0F, -2.0F);
        float _Complex b = __builtin_complex(0.0F, 0.0F);
        float _Complex c = __builtin_complex(5.0F, 6.0F);

        cladiv_(&a, &b, &c);

        ASSERT_EQ_FLT(crealf(c), 0.0F, 0.0F, "real part zeroed");
        ASSERT_EQ_FLT(cimagf(c), 0.0F, 0.0F, "imag part zeroed");
    }
}

int main(void) {
    srand(42);
    test_cladiv_regular_case();
    test_cladiv_imag_dominant_branch();
    test_cladiv_large_scaling_case();
    test_cladiv_zero_denominator();
    print_test_summary("cladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
