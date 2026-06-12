/* Test for dgesveq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesveq_(int *m, int *n, double *a, int *lda, double *b, int *ldb, double *x, int *ldx, double *work, int *lwork, int *info);

static void test_dgesveq_basic(void) {
    TEST_SUITE("dgesveq_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        double b[1] = {2.0};
        int ldb = 1;
        double x[1] = {3.0};
        int ldx = 1;
        double work[1] = {0.0};
        int lwork = 0;
        int info = 0;

        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dgesveq_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dgesveq_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dgesveq_ short lda info");

        lda = 1;
        ldb = 0;
        info = 0;
        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);
        ASSERT_EQ_INT(-6, info, "dgesveq_ short ldb info");
    }

    TEST_CASE("zero-size input returns success and preserves x");
    {
        int m = 0;
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double b[1] = {2.0};
        int ldb = 0;
        double x[1] = {7.0};
        int ldx = 0;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgesveq_ zero-size info");
        ASSERT_EQ_DBL(7.0, x[0], 0.0, "dgesveq_ zero-size preserves x");
    }

    TEST_CASE("valid input zeroes the active n-by-n block of x only");
    {
        int m = 1;
        int n = 2;
        double a[2] = {1.0, 2.0};
        int lda = 1;
        double b[2] = {3.0, 4.0};
        int ldb = 1;
        double x[6] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0};
        int ldx = 3;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dgesveq_(&m, &n, a, &lda, b, &ldb, x, &ldx, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgesveq_ valid info");
        ASSERT_EQ_DBL(0.0, x[0], 0.0, "dgesveq_ valid x[0]");
        ASSERT_EQ_DBL(0.0, x[1], 0.0, "dgesveq_ valid x[1]");
        ASSERT_EQ_DBL(7.0, x[2], 0.0, "dgesveq_ valid preserves padding row in column 0");
        ASSERT_EQ_DBL(0.0, x[3], 0.0, "dgesveq_ valid x[3]");
        ASSERT_EQ_DBL(0.0, x[4], 0.0, "dgesveq_ valid x[4]");
        ASSERT_EQ_DBL(4.0, x[5], 0.0, "dgesveq_ valid preserves padding row in column 1");
    }
}

int main(void) {
    srand(42);
    test_dgesveq_basic();
    print_test_summary("dgesveq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
