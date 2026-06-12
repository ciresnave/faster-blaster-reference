/* Test for claic1_ */
#include "../test_common.h"
#include <stdio.h>

extern void claic1_(int *job, int *j, float _Complex *x, float *sest, float _Complex *w, float _Complex *gamma,
                    float *sestpr, float _Complex *s, float _Complex *c__);

static void test_claic1_basic(void) {
    TEST_SUITE("claic1_ basic");
    TEST_CASE("Largest singular value special case");
    {
        int job = 1;
        int j = 1;
        float _Complex x[1] = {1.0f + 0.0f * _Complex_I};
        float sest = 0.0f;
        float _Complex w[1] = {3.0f + 0.0f * _Complex_I};
        float _Complex gamma = 4.0f + 0.0f * _Complex_I;
        float sestpr = -1.0f;
        float _Complex s = 0.0f + 0.0f * _Complex_I;
        float _Complex c = 0.0f + 0.0f * _Complex_I;

        claic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_FLT(sestpr, 5.0f, 1.0e-6f, "largest sestpr");
        ASSERT_EQ_FLT(__real__ s, 0.6f, 1.0e-6f, "largest s real");
        ASSERT_EQ_FLT(__imag__ s, 0.0f, 1.0e-6f, "largest s imag");
        ASSERT_EQ_FLT(__real__ c, 0.8f, 1.0e-6f, "largest c real");
        ASSERT_EQ_FLT(__imag__ c, 0.0f, 1.0e-6f, "largest c imag");
    }

    TEST_CASE("Smallest singular value special case preserves complex phases");
    {
        int job = 2;
        int j = 1;
        float _Complex x[1] = {1.0f + 0.0f * _Complex_I};
        float sest = 0.0f;
        float _Complex w[1] = {2.0f + 1.0f * _Complex_I};
        float _Complex gamma = 3.0f - 4.0f * _Complex_I;
        float sestpr = -1.0f;
        float _Complex s = 0.0f + 0.0f * _Complex_I;
        float _Complex c = 0.0f + 0.0f * _Complex_I;

        claic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_FLT(sestpr, 0.0f, 1.0e-6f, "smallest sestpr");
        ASSERT_EQ_FLT(__real__ s, -0.5477226f, 1.0e-6f, "smallest s real");
        ASSERT_EQ_FLT(__imag__ s, -0.7302967f, 1.0e-6f, "smallest s imag");
        ASSERT_EQ_FLT(__real__ c, 0.3651484f, 1.0e-6f, "smallest c real");
        ASSERT_EQ_FLT(__imag__ c, -0.1825742f, 1.0e-6f, "smallest c imag");
    }
}

int main(void) {
    srand(42);
    test_claic1_basic();
    print_test_summary("claic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
