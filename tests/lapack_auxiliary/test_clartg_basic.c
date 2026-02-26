/* Tests for clartg_ - generate complex Givens plane rotation */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>

extern void clartg_(float _Complex *f, float _Complex *g, float *cs,
                    float _Complex *sn, float _Complex *r);

static void test_clartg_g_zero(void) {
    TEST_SUITE("clartg_ g=0");
    TEST_CASE("g=0: cs=1, sn=0, r=f");
    {
        float _Complex f = __builtin_complex(3.0f, 0.0f);
        float _Complex g = __builtin_complex(0.0f, 0.0f);
        float cs = 0.0f;
        float _Complex sn = __builtin_complex(0.0f,0.0f);
        float _Complex r  = __builtin_complex(0.0f,0.0f);
        clartg_(&f, &g, &cs, &sn, &r);
        ASSERT_EQ_FLT(cs, 1.0f, 1e-6f, "cs=1 when g=0");
        ASSERT_EQ_FLT(crealf(sn), 0.0f, 1e-6f, "sn=0 when g=0");
        ASSERT_EQ_FLT(crealf(r), 3.0f, 1e-6f, "r=f when g=0");
    }
}

static void test_clartg_f_zero(void) {
    TEST_SUITE("clartg_ f=0");
    TEST_CASE("f=0: cs=0, sn=1, r=g");
    {
        float _Complex f = __builtin_complex(0.0f, 0.0f);
        float _Complex g = __builtin_complex(4.0f, 0.0f);
        float cs = 0.0f;
        float _Complex sn = __builtin_complex(0.0f,0.0f);
        float _Complex r  = __builtin_complex(0.0f,0.0f);
        clartg_(&f, &g, &cs, &sn, &r);
        ASSERT_EQ_FLT(cs, 0.0f, 1e-6f, "cs=0 when f=0");
        ASSERT_EQ_FLT(crealf(sn), 1.0f, 1e-6f, "sn=1 when f=0");
        ASSERT_EQ_FLT(crealf(r), 4.0f, 1e-6f, "r=g when f=0");
    }
}

static void test_clartg_unit_norm(void) {
    TEST_SUITE("clartg_ unit norm");
    TEST_CASE("cs^2 + |sn|^2 = 1 for real f=3, g=4");
    {
        float _Complex f = __builtin_complex(3.0f, 0.0f);
        float _Complex g = __builtin_complex(4.0f, 0.0f);
        float cs = 0.0f;
        float _Complex sn = __builtin_complex(0.0f,0.0f);
        float _Complex r  = __builtin_complex(0.0f,0.0f);
        clartg_(&f, &g, &cs, &sn, &r);
        float norm_sq = cs*cs + crealf(sn)*crealf(sn) + cimagf(sn)*cimagf(sn);
        ASSERT_EQ_FLT(norm_sq, 1.0f, 1e-5f, "cs^2 + |sn|^2 = 1");
        ASSERT_EQ_FLT(cabsf(r), 5.0f, 1e-5f, "|r| = sqrt(9+16) = 5");
    }
}

static void test_clartg_complex_f(void) {
    TEST_SUITE("clartg_ complex f, g=0");
    TEST_CASE("g=0, complex f: cs=1, sn=0");
    {
        float _Complex f = __builtin_complex(3.0f, 4.0f);  /* |f|=5 */
        float _Complex g = __builtin_complex(0.0f, 0.0f);
        float cs = 0.0f;
        float _Complex sn = __builtin_complex(0.0f,0.0f);
        float _Complex r  = __builtin_complex(0.0f,0.0f);
        clartg_(&f, &g, &cs, &sn, &r);
        ASSERT_EQ_FLT(cs, 1.0f, 1e-6f, "cs=1 for complex f, g=0");
        ASSERT_EQ_FLT(crealf(sn), 0.0f, 1e-6f, "sn=0 for complex f, g=0");
    }
}

int main(void) {
    srand(42);
    test_clartg_g_zero();
    test_clartg_f_zero();
    test_clartg_unit_norm();
    test_clartg_complex_f();
    print_test_summary("clartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}