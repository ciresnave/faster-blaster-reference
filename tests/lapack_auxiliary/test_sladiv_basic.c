/* Tests for sladiv_ */
#include "../test_common.h"
#include <float.h>

extern void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q);

static void test_sladiv_real_dominant_branch(void) {
    TEST_SUITE("sladiv_ basic");
    TEST_CASE("Computes a real-dominant denominator case");
    {
        float a = 2.0F;
        float b = 3.0F;
        float c = 5.0F;
        float d = 1.0F;
        float p = 0.0F;
        float q = 0.0F;

        sladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_FLT(p, 0.5F, 1.0e-6F, "real part");
        ASSERT_EQ_FLT(q, 0.5F, 1.0e-6F, "imag part");
    }
}

static void test_sladiv_imag_dominant_branch(void) {
    TEST_CASE("Handles denominator with larger imaginary magnitude");
    {
        float a = 2.0F;
        float b = 3.0F;
        float c = 1.0F;
        float d = 5.0F;
        float p = 0.0F;
        float q = 0.0F;

        sladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_FLT(p, 17.0F / 26.0F, 1.0e-6F, "real part");
        ASSERT_EQ_FLT(q, -7.0F / 26.0F, 1.0e-6F, "imag part");
    }
}

static void test_sladiv_large_scaling_case(void) {
    TEST_CASE("Avoids overflow for large equal numerator and denominator");
    {
        float a = FLT_MAX / 4.0F;
        float b = FLT_MAX / 4.0F;
        float c = FLT_MAX / 4.0F;
        float d = FLT_MAX / 4.0F;
        float p = -1.0F;
        float q = -1.0F;

        sladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_FLT(p, 1.0F, 1.0e-4F, "real part");
        ASSERT_EQ_FLT(q, 0.0F, 1.0e-4F, "imag part");
    }
}

static void test_sladiv_tiny_scaling_case(void) {
    TEST_CASE("Avoids underflow for tiny equal numerator and denominator");
    {
        float a = FLT_TRUE_MIN * 8.0F;
        float b = FLT_TRUE_MIN * 8.0F;
        float c = FLT_TRUE_MIN * 8.0F;
        float d = FLT_TRUE_MIN * 8.0F;
        float p = -1.0F;
        float q = -1.0F;

        sladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_FLT(p, 1.0F, 1.0e-4F, "real part");
        ASSERT_EQ_FLT(q, 0.0F, 1.0e-4F, "imag part");
    }
}

int main(void) {
    srand(42);
    test_sladiv_real_dominant_branch();
    test_sladiv_imag_dominant_branch();
    test_sladiv_large_scaling_case();
    test_sladiv_tiny_scaling_case();
    print_test_summary("sladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
