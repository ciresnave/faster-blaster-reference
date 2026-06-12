/* Deterministic tests for cgivnm_. */
#include "../test_common.h"

#include "complex_math_builtins.h"

extern void cgivnm_(float _Complex *a, float _Complex *b, float *c, float _Complex *s, float _Complex *r);

static float _Complex fb_test_complexf(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_cgivnm_residual(float _Complex f, float _Complex g, float c, float _Complex s, float *real_part,
                               float *imag_part) {
    const float f_real = crealf(f);
    const float f_imag = cimagf(f);
    const float g_real = crealf(g);
    const float g_imag = cimagf(g);
    const float s_real = crealf(s);
    const float s_imag = cimagf(s);

    *real_part = -((s_real * f_real) + (s_imag * f_imag)) + (c * g_real);
    *imag_part = -((s_real * f_imag) - (s_imag * f_real)) + (c * g_imag);
}

static void test_cgivnm_basic(void) {
    TEST_SUITE("cgivnm_ basic");

    TEST_CASE("Returns identity rotation when g is zero");
    {
        float _Complex a = fb_test_complexf(3.0f, 0.0f);
        float _Complex b = fb_test_complexf(0.0f, 0.0f);
        float c = 0.0f;
        float _Complex s = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);

        cgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_FLT(c, 1.0f, 1.0e-6f, "cgivnm g=0 cosine");
        ASSERT_EQ_FLT(crealf(s), 0.0f, 1.0e-6f, "cgivnm g=0 sine real");
        ASSERT_EQ_FLT(cimagf(s), 0.0f, 1.0e-6f, "cgivnm g=0 sine imag");
        ASSERT_EQ_FLT(crealf(r), 3.0f, 1.0e-6f, "cgivnm g=0 radius real");
        ASSERT_EQ_FLT(cimagf(r), 0.0f, 1.0e-6f, "cgivnm g=0 radius imag");
    }

    TEST_CASE("Returns real positive radius when f is zero");
    {
        float _Complex a = fb_test_complexf(0.0f, 0.0f);
        float _Complex b = fb_test_complexf(3.0f, -4.0f);
        float c = 0.0f;
        float _Complex s = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);

        cgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_FLT(c, 0.0f, 1.0e-6f, "cgivnm f=0 cosine");
        ASSERT_EQ_FLT(crealf(s), 0.6f, 1.0e-6f, "cgivnm f=0 sine real");
        ASSERT_EQ_FLT(cimagf(s), 0.8f, 1.0e-6f, "cgivnm f=0 sine imag");
        ASSERT_EQ_FLT(crealf(r), 5.0f, 1.0e-6f, "cgivnm f=0 radius real");
        ASSERT_EQ_FLT(cimagf(r), 0.0f, 1.0e-6f, "cgivnm f=0 radius imag");
    }

    TEST_CASE("Matches complex Givens identities for general inputs");
    {
        float _Complex a = fb_test_complexf(3.0f, 4.0f);
        float _Complex b = fb_test_complexf(1.0f, -2.0f);
        float c = 0.0f;
        float _Complex s = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);
        float residual_real;
        float residual_imag;
        float unit_norm;

        cgivnm_(&a, &b, &c, &s, &r);

        fb_cgivnm_residual(a, b, c, s, &residual_real, &residual_imag);
        unit_norm = (c * c) + (crealf(s) * crealf(s)) + (cimagf(s) * cimagf(s));

        ASSERT_EQ_FLT(unit_norm, 1.0f, 1.0e-5f, "cgivnm unit norm");
        ASSERT_EQ_FLT(residual_real, 0.0f, 1.0e-5f, "cgivnm annihilation real");
        ASSERT_EQ_FLT(residual_imag, 0.0f, 1.0e-5f, "cgivnm annihilation imag");
        ASSERT_TRUE(isfinite(crealf(r)) && isfinite(cimagf(r)), "cgivnm radius finite");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        float _Complex a = fb_test_complexf(3.0e30f, 4.0e30f);
        float _Complex b = fb_test_complexf(-5.0e30f, 12.0e30f);
        float c = 0.0f;
        float _Complex s = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);
        float residual_real;
        float residual_imag;
        float unit_norm;

        cgivnm_(&a, &b, &c, &s, &r);

        fb_cgivnm_residual(a, b, c, s, &residual_real, &residual_imag);
        unit_norm = (c * c) + (crealf(s) * crealf(s)) + (cimagf(s) * cimagf(s));

        ASSERT_TRUE(isfinite(c), "cgivnm scaled cosine finite");
        ASSERT_TRUE(isfinite(crealf(s)) && isfinite(cimagf(s)), "cgivnm scaled sine finite");
        ASSERT_TRUE(isfinite(crealf(r)) && isfinite(cimagf(r)), "cgivnm scaled radius finite");
        ASSERT_EQ_FLT(unit_norm, 1.0f, 5.0e-5f, "cgivnm scaled unit norm");
        ASSERT_EQ_FLT(residual_real, 0.0f, 5.0e24f, "cgivnm scaled annihilation real");
        ASSERT_EQ_FLT(residual_imag, 0.0f, 5.0e24f, "cgivnm scaled annihilation imag");
    }
}

int main(void) {
    srand(42);
    test_cgivnm_basic();
    print_test_summary("cgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
