/* Test for dlassq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlassq2_(int *n, double *x, int *incx, double *scale, double *sumsq);

static void test_dlassq2_basic(void) {
    TEST_SUITE("dlassq2_ basic");

    TEST_CASE("null input pointer leaves scale and sumsq unchanged");
    {
        int n = 3;
        int incx = 1;
        double scale = 7.0;
        double sumsq = 8.0;

        dlassq2_(&n, NULL, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 7.0, 0.0, "dlassq2_ null input preserves scale");
        ASSERT_EQ_DBL(sumsq, 8.0, 0.0, "dlassq2_ null input preserves sumsq");
    }

    TEST_CASE("n=0 quick return leaves scale and sumsq unchanged");
    {
        int n = 0;
        int incx = 2;
        double x[1] = {3.0};
        double scale = 5.0;
        double sumsq = 6.0;

        dlassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 5.0, 0.0, "dlassq2_ n=0 preserves scale");
        ASSERT_EQ_DBL(sumsq, 6.0, 0.0, "dlassq2_ n=0 preserves sumsq");
    }

    TEST_CASE("stride input from an empty state computes the scaled sum of squares");
    {
        int n = 2;
        int incx = 2;
        double x[4] = {3.0, 99.0, 4.0, 88.0};
        double scale = 0.0;
        double sumsq = 0.0;

        dlassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0E-12, "dlassq2_ stride case final scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0E-12, "dlassq2_ stride case final sumsq");
    }

    TEST_CASE("existing larger scale is preserved while sumsq accumulates");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {3.0, 4.0};
        double scale = 5.0;
        double sumsq = 2.0;

        dlassq2_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 5.0, 0.0, "dlassq2_ preserves larger incoming scale");
        ASSERT_EQ_DBL(sumsq, 3.0, 1.0E-12, "dlassq2_ updates sumsq against existing scale");
    }
}

int main(void) {
    srand(42);
    test_dlassq2_basic();
    print_test_summary("dlassq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
