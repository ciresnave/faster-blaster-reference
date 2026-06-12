/* Test for sconvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sconvx_(int *m, int *n, float *a, int *lda, float *b, int *ldb, float *alpha, float *result, int *ldresult, int *info);

static void test_sconvx_basic(void) {
    TEST_SUITE("sconvx_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldresult = 1;
        int info = 0;
        float a[1] = {1.0F};
        float b[1] = {2.0F};
        float alpha = 0.25F;
        float result[1] = {0.0F};

        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-1, info, "sconvx_ negative m info");

        m = 1;
        n = -1;
        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-2, info, "sconvx_ negative n info");

        n = 1;
        lda = 0;
        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-4, info, "sconvx_ short lda info");

        lda = 1;
        ldb = 0;
        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-6, info, "sconvx_ short ldb info");

        ldb = 1;
        ldresult = 0;
        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);
        ASSERT_EQ_INT(-9, info, "sconvx_ short ldresult info");
    }

    TEST_CASE("computes the convex combination elementwise");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        int ldresult = 3;
        int info = -1;
        float a[6] = {1.0F, 2.0F, 91.0F, 3.0F, 4.0F, 92.0F};
        float b[6] = {5.0F, 6.0F, 81.0F, 7.0F, 8.0F, 82.0F};
        float alpha = 0.25F;
        float result[6] = {70.0F, 70.0F, 700.0F, 71.0F, 71.0F, 710.0F};

        sconvx_(&m, &n, a, &lda, b, &ldb, &alpha, result, &ldresult, &info);

        ASSERT_EQ_INT(0, info, "sconvx_ valid case succeeds");
        ASSERT_EQ_FLT(result[0], 4.0F, 1.0E-6F, "sconvx_ result(0,0)");
        ASSERT_EQ_FLT(result[1], 5.0F, 1.0E-6F, "sconvx_ result(1,0)");
        ASSERT_EQ_FLT(result[2], 700.0F, 0.0F, "sconvx_ preserves column 0 padding");
        ASSERT_EQ_FLT(result[3], 6.0F, 1.0E-6F, "sconvx_ result(0,1)");
        ASSERT_EQ_FLT(result[4], 7.0F, 1.0E-6F, "sconvx_ result(1,1)");
        ASSERT_EQ_FLT(result[5], 710.0F, 0.0F, "sconvx_ preserves column 1 padding");
    }
}

int main(void) {
    srand(42);
    test_sconvx_basic();
    print_test_summary("sconvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
