/* Test for slassq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slassq2_(int *n, float *x, int *incx, float *scale, float *sumsq);

static void test_slassq2_basic(void) {
    TEST_SUITE("slassq2_ basic");

    TEST_CASE("null input pointer leaves scale and sumsq unchanged");
    {
        int n = 3;
        int incx = 1;
        float scale = 7.0F;
        float sumsq = 8.0F;

        slassq2_(&n, NULL, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 7.0F, 0.0F, "slassq2_ null input preserves scale");
        ASSERT_EQ_FLT(sumsq, 8.0F, 0.0F, "slassq2_ null input preserves sumsq");
    }

    TEST_CASE("n=0 quick return leaves scale and sumsq unchanged");
    {
        int n = 0;
        int incx = 2;
        float x[1] = {3.0F};
        float scale = 5.0F;
        float sumsq = 6.0F;

        slassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 5.0F, 0.0F, "slassq2_ n=0 preserves scale");
        ASSERT_EQ_FLT(sumsq, 6.0F, 0.0F, "slassq2_ n=0 preserves sumsq");
    }

    TEST_CASE("stride input from an empty state computes the scaled sum of squares");
    {
        int n = 2;
        int incx = 2;
        float x[4] = {3.0F, 99.0F, 4.0F, 88.0F};
        float scale = 0.0F;
        float sumsq = 0.0F;

        slassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0E-6F, "slassq2_ stride case final scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0E-6F, "slassq2_ stride case final sumsq");
    }

    TEST_CASE("existing larger scale is preserved while sumsq accumulates");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {3.0F, 4.0F};
        float scale = 5.0F;
        float sumsq = 2.0F;

        slassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 5.0F, 0.0F, "slassq2_ preserves larger incoming scale");
        ASSERT_EQ_FLT(sumsq, 3.0F, 1.0E-6F, "slassq2_ updates sumsq against existing scale");
    }
}

int main(void) {
    srand(42);
    test_slassq2_basic();
    print_test_summary("slassq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
