/* Test for slaic1_ */
#include "../test_common.h"
#include <stdio.h>

extern void slaic1_(int *job, int *j, float *x, float *sest, float *w, float *gamma, float *sestpr, float *s,
                    float *c__);

static void test_slaic1_basic(void) {
    TEST_SUITE("slaic1_ basic");
    TEST_CASE("Largest singular value special case");
    {
        int job = 1;
        int j = 1;
        float x[1] = {1.0f};
        float sest = 0.0f;
        float w[1] = {3.0f};
        float gamma = 4.0f;
        float sestpr = -1.0f;
        float s = 0.0f;
        float c = 0.0f;

        slaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_FLT(sestpr, 5.0f, 1.0e-6f, "largest sestpr");
        ASSERT_EQ_FLT(s, 0.6f, 1.0e-6f, "largest s");
        ASSERT_EQ_FLT(c, 0.8f, 1.0e-6f, "largest c");
    }

    TEST_CASE("Smallest singular value special case");
    {
        int job = 2;
        int j = 1;
        float x[1] = {1.0f};
        float sest = 0.0f;
        float w[1] = {3.0f};
        float gamma = 4.0f;
        float sestpr = -1.0f;
        float s = 0.0f;
        float c = 0.0f;

        slaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_FLT(sestpr, 0.0f, 1.0e-6f, "smallest sestpr");
        ASSERT_EQ_FLT(s, -0.8f, 1.0e-6f, "smallest s");
        ASSERT_EQ_FLT(c, 0.6f, 1.0e-6f, "smallest c");
    }
}

int main(void) {
    srand(42);
    test_slaic1_basic();
    print_test_summary("slaic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
