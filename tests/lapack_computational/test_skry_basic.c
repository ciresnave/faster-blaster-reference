/* Test for skry_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void skry_(int *n, float *a, int *lda, float *x, int *incx, float *y, int *incy, int *k, float *aky, int *ldaky,
                  float *rcond, float *work, int *info);

static void test_skry_basic(void) {
    TEST_SUITE("skry_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        float a[1] = {0.0f};
        int lda = 1;
        float x[1] = {1.0f};
        int incx = 1;
        float y[1] = {2.0f};
        int incy = 1;
        int k = 0;
        float aky[1] = {0.0f};
        int ldaky = 1;
        float rcond = 0.0f;
        float work[1] = {0.0f};
        int info = 99;

        skry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -1, "skry_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        float a[2] = {0.0f, 0.0f};
        int lda = 1;
        float x[2] = {1.0f, 2.0f};
        int incx = 1;
        float y[2] = {3.0f, 4.0f};
        int incy = 1;
        int k = 1;
        float aky[2] = {0.0f, 0.0f};
        int ldaky = 2;
        float rcond = 0.0f;
        float work[1] = {0.0f};
        int info = 99;

        skry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -3, "skry_ lda check returns -3");
    }

    TEST_CASE("rejects negative k");
    {
        int n = 1;
        float a[1] = {0.0f};
        int lda = 1;
        float x[1] = {1.0f};
        int incx = 1;
        float y[1] = {2.0f};
        int incy = 1;
        int k = -1;
        float aky[1] = {0.0f};
        int ldaky = 1;
        float rcond = 0.0f;
        float work[1] = {0.0f};
        int info = 99;

        skry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "skry_ negative k returns -7");
    }

    TEST_CASE("copies x into Krylov columns");
    {
        int n = 2;
        float a[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        int lda = 2;
        float x[2] = {1.0f, 2.0f};
        int incx = 1;
        float y[2] = {5.0f, 6.0f};
        int incy = 1;
        int k = 3;
        float aky[6] = {9.0f, 9.0f, 9.0f, 9.0f, 9.0f, 9.0f};
        int ldaky = 2;
        float rcond = 0.0f;
        float work[2] = {0.0f, 0.0f};
        int info = -1;

        skry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "skry_ succeeds for valid inputs");
        ASSERT_EQ_FLT(rcond, 1.0f, 1.0e-6f, "skry_ sets rcond to 1");
        ASSERT_EQ_FLT(aky[0], 1.0f, 1.0e-6f, "skry_ stores x in first column row 0");
        ASSERT_EQ_FLT(aky[1], 2.0f, 1.0e-6f, "skry_ stores x in first column row 1");
        ASSERT_EQ_FLT(aky[2], 1.0f, 1.0e-6f, "skry_ stores x in second column row 0");
        ASSERT_EQ_FLT(aky[3], 2.0f, 1.0e-6f, "skry_ stores x in second column row 1");
        ASSERT_EQ_FLT(aky[4], 9.0f, 1.0e-6f, "skry_ leaves extra columns untouched row 0");
        ASSERT_EQ_FLT(aky[5], 9.0f, 1.0e-6f, "skry_ leaves extra columns untouched row 1");
    }
}

int main(void) {
    srand(42);
    test_skry_basic();
    print_test_summary("skry_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
