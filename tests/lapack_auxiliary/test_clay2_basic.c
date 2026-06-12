/* Test for clay2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clay2_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1, float _Complex *rt2);

static float _Complex fc(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void assert_fc_close(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(__real__(actual), __real__(expected), tol, real_label);
    ASSERT_EQ_FLT(__imag__(actual), __imag__(expected), tol, imag_label);
}

static void test_clay2_basic(void) {
    TEST_SUITE("clay2_ basic");
    TEST_CASE("computes exact complex roots for a non-trivial symmetric matrix");
    {
        float _Complex a = fc(2.0F, 0.0F);
        float _Complex b = fc(0.0F, 1.0F);
        float _Complex c = fc(2.0F, 0.0F);
        float _Complex rt1 = fc(0.0F, 0.0F);
        float _Complex rt2 = fc(0.0F, 0.0F);

        clay2_(&a, &b, &c, &rt1, &rt2);
        assert_fc_close(rt1, fc(2.0F, 1.0F), 1e-5F, "non-trivial rt1");
        assert_fc_close(rt2, fc(2.0F, -1.0F), 1e-5F, "non-trivial rt2");
    }

    TEST_CASE("zero off-diagonal returns a repeated complex root");
    {
        float _Complex a = fc(1.5F, -0.5F);
        float _Complex b = fc(0.0F, 0.0F);
        float _Complex c = fc(1.5F, -0.5F);
        float _Complex rt1 = fc(0.0F, 0.0F);
        float _Complex rt2 = fc(0.0F, 0.0F);

        clay2_(&a, &b, &c, &rt1, &rt2);
        assert_fc_close(rt1, fc(1.5F, -0.5F), 1e-5F, "repeated root rt1");
        assert_fc_close(rt2, fc(1.5F, -0.5F), 1e-5F, "repeated root rt2");
    }
}

int main(void) {
    srand(42);
    test_clay2_basic();
    print_test_summary("clay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
