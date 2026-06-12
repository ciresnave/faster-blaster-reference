/* Test for sgesveq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesveq_(int *m, int *n, float *a, int *lda, float *b, int *ldb, float *x, int *ldx, float *work, int *lwork, int *info);

static void test_sgesveq_basic(void) {
    TEST_SUITE("sgesveq_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float b[1] = {2.0F};
        int ldb = 1;
        float x[1] = {3.0F};
        int ldx = 1;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = 0;

        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sgesveq_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sgesveq_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "sgesveq_ short lda info");

        lda = 1;
        ldb = 0;
        info = 0;
        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-6, info, "sgesveq_ short ldb info");
    }

    TEST_CASE("zero-size input returns success and preserves x");
    {
        int m = 0;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float b[1] = {2.0F};
        int ldb = 0;
        float x[1] = {7.0F};
        int ldx = 0;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgesveq_ zero-size info");
        ASSERT_EQ_FLT(7.0F, x[0], 0.0F, "sgesveq_ zero-size preserves x");
    }

    TEST_CASE("valid input zeroes the active n-by-n block of x only");
    {
        int m = 1;
        int n = 2;
        float a[2] = {1.0F, 2.0F};
        int lda = 1;
        float b[2] = {3.0F, 4.0F};
        int ldb = 1;
        float x[6] = {9.0F, 8.0F, 7.0F, 6.0F, 5.0F, 4.0F};
        int ldx = 3;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgesveq_ valid info");
        ASSERT_EQ_FLT(0.0F, x[0], 0.0F, "sgesveq_ valid x[0]");
        ASSERT_EQ_FLT(0.0F, x[1], 0.0F, "sgesveq_ valid x[1]");
        ASSERT_EQ_FLT(7.0F, x[2], 0.0F, "sgesveq_ valid preserves padding row in column 0");
        ASSERT_EQ_FLT(0.0F, x[3], 0.0F, "sgesveq_ valid x[3]");
        ASSERT_EQ_FLT(0.0F, x[4], 0.0F, "sgesveq_ valid x[4]");
        ASSERT_EQ_FLT(4.0F, x[5], 0.0F, "sgesveq_ valid preserves padding row in column 1");
    }
}

int main(void) {
    srand(42);
    test_sgesveq_basic();
    print_test_summary("sgesveq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
