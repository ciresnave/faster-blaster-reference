/* Test for cgrowf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void cgrowf_(int *m, int *n, float *a, int *lda, float *u, int *ldu, float *grow, int *info);

static void test_cgrowf_basic(void) {
    TEST_SUITE("cgrowf_ basic");

    TEST_CASE("computes Frobenius growth for interleaved complex storage");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int ldu = 1;
        float a[4] = {3.0F, 4.0F, 0.0F, 0.0F};
        float u[4] = {6.0F, 8.0F, 0.0F, 0.0F};
        float grow = 0.0F;
        int info = -1;

        cgrowf_(&m, &n, a, &lda, u, &ldu, &grow, &info);

        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(grow, 2.0F, 1.0e-6F, "frobenius growth");
    }

    TEST_CASE("argument validation and zero matrix edge cases");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldu = 1;
        float grow = -1.0F;
        int info = 0;
        float a_valid[2] = {1.0F, 0.0F};
        float u[2] = {1.0F, 0.0F};

        cgrowf_(&m, &n, NULL, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -3, "null A info");

        info = 0;
        cgrowf_(&m, &n, a_valid, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -5, "null U info");

        m = 2;
        n = 1;
        lda = 1;
        ldu = 2;
        info = 0;
        cgrowf_(&m, &n, a_valid, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -4, "short lda info");

        lda = 2;
        ldu = 1;
        info = 0;
        cgrowf_(&m, &n, a_valid, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -6, "short ldu info");

        float a[2] = {0.0F, 0.0F};
        m = 1;
        n = 1;
        lda = 1;
        ldu = 1;
        info = -1;
        grow = 0.0F;
        cgrowf_(&m, &n, a, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero matrix info");
        ASSERT_EQ_FLT(grow, 1.0F, 0.0F, "zero matrix growth");
    }

    TEST_CASE("non-positive dimensions allow null-safe quick returns");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        int ldu = 1;
        float grow = -2.0F;
        int info = -7;

        cgrowf_(&m, &n, NULL, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero m info");
        ASSERT_EQ_FLT(grow, 1.0F, 0.0F, "zero m growth");

        m = 2;
        n = 0;
        lda = 2;
        ldu = 2;
        grow = -3.0F;
        info = -8;
        cgrowf_(&m, &n, NULL, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero n info");
        ASSERT_EQ_FLT(grow, 1.0F, 0.0F, "zero n growth");
    }
}

int main(void) {
    srand(42);
    test_cgrowf_basic();
    print_test_summary("cgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
