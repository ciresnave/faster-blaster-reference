/* Test for sgdmm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sgdmm_(int *m, int *n, float *d, float *a, int *lda, float *result, int *ldresult, int *info);

static void test_sgdmm_basic(void) {
    TEST_SUITE("sgdmm_ basic");

    TEST_CASE("scales each row into the output matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldresult = 3;
        float d[2] = {10.0F, -1.0F};
        float a[6] = {1.0F, 2.0F, 7.0F, 3.0F, 4.0F, 7.0F};
        float result[6] = {99.0F, 99.0F, 77.0F, 99.0F, 99.0F, 77.0F};
        int info = -1;

        sgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(result[0], 10.0F, 0.0F, "col 0 row 0");
        ASSERT_EQ_FLT(result[1], -2.0F, 0.0F, "col 0 row 1");
        ASSERT_EQ_FLT(result[3], 30.0F, 0.0F, "col 1 row 0");
        ASSERT_EQ_FLT(result[4], -4.0F, 0.0F, "col 1 row 1");
        ASSERT_EQ_FLT(result[2], 77.0F, 0.0F, "guard 0");
        ASSERT_EQ_FLT(result[5], 77.0F, 0.0F, "guard 1");
    }

    TEST_CASE("reports invalid leading dimensions");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int ldresult = 2;
        float d[2] = {1.0F, 1.0F};
        float a[2] = {1.0F, 2.0F};
        float result[2] = {8.0F, 9.0F};
        int info = 0;

        sgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, -5, "invalid lda");

        lda = 2;
        ldresult = 1;
        info = 0;
        sgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, -7, "invalid ldresult");
    }
}

int main(void) {
    srand(42);
    test_sgdmm_basic();
    print_test_summary("sgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
