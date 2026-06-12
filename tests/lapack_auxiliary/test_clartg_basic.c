/* Tests for clartg_ - generate complex Givens plane rotation */
#include "../test_common.h"
#include "complex_math_builtins.h"

extern void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);

static float _Complex fb_test_complexf(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_clartg_residual(float _Complex f, float _Complex g, float cs, float _Complex sn, float *real_part,
                               float *imag_part) {
    const float f_real = crealf(f);
    const float f_imag = cimagf(f);
    const float g_real = crealf(g);
    const float g_imag = cimagf(g);
    const float sn_real = crealf(sn);
    const float sn_imag = cimagf(sn);

    *real_part = -((sn_real * f_real) + (sn_imag * f_imag)) + (cs * g_real);
    *imag_part = -((sn_real * f_imag) - (sn_imag * f_real)) + (cs * g_imag);
}

static void test_clartg_basic(void) {
    TEST_SUITE("clartg_ basic");
    TEST_CASE("Returns identity rotation when g is zero");
    {
        float _Complex f = fb_test_complexf(3.0f, 0.0f);
        float _Complex g = fb_test_complexf(0.0f, 0.0f);
        float cs = 0.0f;
        float _Complex sn = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);

        clartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 1.0f, 1.0e-6f, "clartg g=0 cosine");
        ASSERT_EQ_FLT(crealf(sn), 0.0f, 1.0e-6f, "clartg g=0 sine real");
        ASSERT_EQ_FLT(cimagf(sn), 0.0f, 1.0e-6f, "clartg g=0 sine imag");
        ASSERT_EQ_FLT(crealf(r), 3.0f, 1.0e-6f, "clartg g=0 r real");
        ASSERT_EQ_FLT(cimagf(r), 0.0f, 1.0e-6f, "clartg g=0 r imag");
    }

    TEST_CASE("Returns real positive r when f is zero");
    {
        float _Complex f = fb_test_complexf(0.0f, 0.0f);
        float _Complex g = fb_test_complexf(3.0f, -4.0f);
        float cs = 0.0f;
        float _Complex sn = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);

        clartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 0.0f, 1.0e-6f, "clartg f=0 cosine");
        ASSERT_EQ_FLT(crealf(sn), 0.6f, 1.0e-6f, "clartg f=0 sine real");
        ASSERT_EQ_FLT(cimagf(sn), 0.8f, 1.0e-6f, "clartg f=0 sine imag");
        ASSERT_EQ_FLT(crealf(r), 5.0f, 1.0e-6f, "clartg f=0 r real");
        ASSERT_EQ_FLT(cimagf(r), 0.0f, 1.0e-6f, "clartg f=0 r imag");
    }

    TEST_CASE("Matches LAPACK identities for general complex inputs");
    {
        float _Complex f = fb_test_complexf(3.0f, 4.0f);
        float _Complex g = fb_test_complexf(1.0f, -2.0f);
        float cs = 0.0f;
        float _Complex sn = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);
        float unit_norm;
        float residual_real;
        float residual_imag;
        float _Complex expected_r;
        float f_abs;
        float g_abs;
        float expected_norm;

        clartg_(&f, &g, &cs, &sn, &r);

        f_abs = cabsf(f);
        g_abs = cabsf(g);
        expected_norm = sqrtf((f_abs * f_abs) + (g_abs * g_abs));
        unit_norm = (cs * cs) + (crealf(sn) * crealf(sn)) + (cimagf(sn) * cimagf(sn));
        fb_clartg_residual(f, g, cs, sn, &residual_real, &residual_imag);
        expected_r = fb_test_complexf((crealf(f) / f_abs) * expected_norm, (cimagf(f) / f_abs) * expected_norm);

        ASSERT_EQ_FLT(unit_norm, 1.0f, 1.0e-5f, "clartg unit norm");
        ASSERT_EQ_FLT(residual_real, 0.0f, 1.0e-5f, "clartg annihilation real");
        ASSERT_EQ_FLT(residual_imag, 0.0f, 1.0e-5f, "clartg annihilation imag");
        ASSERT_EQ_FLT(crealf(r), crealf(expected_r), 1.0e-5f, "clartg expected r real");
        ASSERT_EQ_FLT(cimagf(r), cimagf(expected_r), 1.0e-5f, "clartg expected r imag");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        float _Complex f = fb_test_complexf(3.0e30f, 4.0e30f);
        float _Complex g = fb_test_complexf(-5.0e30f, 12.0e30f);
        float cs = 0.0f;
        float _Complex sn = fb_test_complexf(0.0f, 0.0f);
        float _Complex r = fb_test_complexf(0.0f, 0.0f);
        float unit_norm;
        float residual_real;
        float residual_imag;

        clartg_(&f, &g, &cs, &sn, &r);

        unit_norm = (cs * cs) + (crealf(sn) * crealf(sn)) + (cimagf(sn) * cimagf(sn));
        fb_clartg_residual(f, g, cs, sn, &residual_real, &residual_imag);

        ASSERT_TRUE(isfinite(cs), "clartg scaled cosine finite");
        ASSERT_TRUE(isfinite(crealf(sn)) && isfinite(cimagf(sn)), "clartg scaled sine finite");
        ASSERT_TRUE(isfinite(crealf(r)) && isfinite(cimagf(r)), "clartg scaled r finite");
        ASSERT_EQ_FLT(unit_norm, 1.0f, 5.0e-5f, "clartg scaled unit norm");
        ASSERT_EQ_FLT(residual_real, 0.0f, 5.0e24f, "clartg scaled annihilation real");
        ASSERT_EQ_FLT(residual_imag, 0.0f, 5.0e24f, "clartg scaled annihilation imag");
    }
}

int main(void) {
    srand(42);
    test_clartg_basic();
    print_test_summary("clartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}