/* Individual test for crotg_ (complex Givens rotation parameter generation) */
#include "../test_common.h"
#include <stdio.h>

extern void crotg_(float _Complex *a, float _Complex *b, float *c, float _Complex *s);

static float _Complex make_crotg_complex(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_crotg_basic(void) {
    TEST_SUITE("crotg_ basic");

    {
        TEST_CASE("crotg(a=3+4i, b=0): identity rotation preserves a and sets s=0");
        float _Complex a = make_crotg_complex(3.0F, 4.0F);
        float _Complex b = make_crotg_complex(0.0F, 0.0F);
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);
        ASSERT_EQ_FLT(c, 1.0F, 1.0e-6F, "crotg identity c");
        ASSERT_EQ_FLT(crealf(s), 0.0F, 1.0e-6F, "crotg identity s.real");
        ASSERT_EQ_FLT(cimagf(s), 0.0F, 1.0e-6F, "crotg identity s.imag");
        ASSERT_EQ_FLT(crealf(a), 3.0F, 1.0e-6F, "crotg identity a.real");
        ASSERT_EQ_FLT(cimagf(a), 4.0F, 1.0e-6F, "crotg identity a.imag");
    }

    {
        TEST_CASE("crotg(a=3, b=4): classic 3-4-5 rotation");
        float _Complex a = make_crotg_complex(3.0F, 0.0F);
        float _Complex b = make_crotg_complex(4.0F, 0.0F);
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);
        ASSERT_EQ_FLT(c, 0.6F, 1.0e-6F, "crotg real c");
        ASSERT_EQ_FLT(crealf(s), 0.8F, 1.0e-6F, "crotg real s.real");
        ASSERT_EQ_FLT(cimagf(s), 0.0F, 1.0e-6F, "crotg real s.imag");
        ASSERT_EQ_FLT(crealf(a), 5.0F, 1.0e-6F, "crotg real a.real");
        ASSERT_EQ_FLT(cimagf(a), 0.0F, 1.0e-6F, "crotg real a.imag");
    }

    {
        TEST_CASE("crotg(a=0, b=3-4i): zero-a branch returns |b| and conjugated phase in s");
        float _Complex a = make_crotg_complex(0.0F, 0.0F);
        float _Complex b = make_crotg_complex(3.0F, -4.0F);
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);
        ASSERT_EQ_FLT(c, 0.0F, 1.0e-6F, "crotg zero-a c");
        ASSERT_EQ_FLT(crealf(s), 0.6F, 1.0e-6F, "crotg zero-a s.real");
        ASSERT_EQ_FLT(cimagf(s), 0.8F, 1.0e-6F, "crotg zero-a s.imag");
        ASSERT_EQ_FLT(crealf(a), 5.0F, 1.0e-6F, "crotg zero-a a.real");
        ASSERT_EQ_FLT(cimagf(a), 0.0F, 1.0e-6F, "crotg zero-a a.imag");
    }

    {
        TEST_CASE("crotg general complex inputs annihilate the second component");
        float _Complex a = make_crotg_complex(1.0F, 2.0F);
        float _Complex b = make_crotg_complex(3.0F, -4.0F);
        const float _Complex original_a = a;
        const float _Complex original_b = b;
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);

        float _Complex rotated_first = (c * original_a) + (s * original_b);
        float _Complex rotated_second = (c * original_b) - (conjf(s) * original_a);
        float s_abs_sq = (crealf(s) * crealf(s)) + (cimagf(s) * cimagf(s));

        ASSERT_EQ_FLT(crealf(rotated_first), crealf(a), 1.0e-5F, "crotg general r.real");
        ASSERT_EQ_FLT(cimagf(rotated_first), cimagf(a), 1.0e-5F, "crotg general r.imag");
        ASSERT_EQ_FLT(crealf(rotated_second), 0.0F, 1.0e-5F, "crotg general zero.real");
        ASSERT_EQ_FLT(cimagf(rotated_second), 0.0F, 1.0e-5F, "crotg general zero.imag");
        ASSERT_EQ_FLT((c * c) + s_abs_sq, 1.0F, 1.0e-5F, "crotg general normalization");
    }
}

int main(void) {
    srand(42);
    test_crotg_basic();
    print_test_summary("crotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
