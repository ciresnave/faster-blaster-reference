/* Test for dconvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dconvx_(int *m, int *n, double *a, int *lda, double *b, int *ldb, double *alpha, double *result, int *ldresult, int *info);

static void test_dconvx_basic(void) {
    TEST_SUITE("dconvx_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldresult = 1;
        int info = 0;
        double a[1] = {1.0};
        double b[1] = {2.0};
        double alpha = 0.25;
        double result[1] = {0.0};

        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-1, info, "dconvx_ negative m info");

        m = 1;
        n = -1;
        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-2, info, "dconvx_ negative n info");

        n = 1;
        lda = 0;
        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-4, info, "dconvx_ short lda info");

        lda = 1;
        ldb = 0;
        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-6, info, "dconvx_ short ldb info");

        ldb = 1;
        ldresult = 0;
        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-9, info, "dconvx_ short ldresult info");
    }

    TEST_CASE("computes the convex combination elementwise");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        int ldresult = 3;
        int info = -1;
        double a[6] = {1.0, 2.0, 91.0, 3.0, 4.0, 92.0};
        double b[6] = {5.0, 6.0, 81.0, 7.0, 8.0, 82.0};
        double alpha = 0.25;
        double result[6] = {70.0, 70.0, 700.0, 71.0, 71.0, 710.0};

        dconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);

        ASSERT_EQ_INT(0, info, "dconvx_ valid case succeeds");
        ASSERT_EQ_DBL(result[0], 4.0, 1.0E-12, "dconvx_ result(0,0)");
        ASSERT_EQ_DBL(result[1], 5.0, 1.0E-12, "dconvx_ result(1,0)");
        ASSERT_EQ_DBL(result[2], 700.0, 0.0, "dconvx_ preserves column 0 padding");
        ASSERT_EQ_DBL(result[3], 6.0, 1.0E-12, "dconvx_ result(0,1)");
        ASSERT_EQ_DBL(result[4], 7.0, 1.0E-12, "dconvx_ result(1,1)");
        ASSERT_EQ_DBL(result[5], 710.0, 0.0, "dconvx_ preserves column 1 padding");
    }
}

int main(void) {
    srand(42);
    test_dconvx_basic();
    print_test_summary("dconvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
