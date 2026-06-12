/* Test for zgrowf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zgrowf_(int *m, int *n, double *a, int *lda, double *u, int *ldu, double *grow, int *info);

static void test_zgrowf_basic(void) {
    TEST_SUITE("zgrowf_ basic");

    TEST_CASE("computes Frobenius growth for interleaved complex storage");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int ldu = 1;
        double a[4] = {3.0, 4.0, 0.0, 0.0};
        double u[4] = {6.0, 8.0, 0.0, 0.0};
        double grow = 0.0;
        int info = -1;

        zgrowf_(&m, &n, a, &lda, u, &ldu, &grow, &info);

        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(grow, 2.0, 1.0e-12, "frobenius growth");
    }

    TEST_CASE("argument validation and zero matrix edge cases");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldu = 1;
        double grow = -1.0;
        int info = 0;
        double a_valid[2] = {1.0, 0.0};
        double u[2] = {1.0, 0.0};

        zgrowf_(&m, &n, NULL, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -3, "null A info");

        info = 0;
        zgrowf_(&m, &n, a_valid, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -5, "null U info");

        m = 2;
        n = 1;
        lda = 1;
        ldu = 2;
        info = 0;
        zgrowf_(&m, &n, a_valid, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -4, "short lda info");

        lda = 2;
        ldu = 1;
        info = 0;
        zgrowf_(&m, &n, a_valid, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, -6, "short ldu info");

        double a[2] = {0.0, 0.0};
        m = 1;
        n = 1;
        lda = 1;
        ldu = 1;
        info = -1;
        grow = 0.0;
        zgrowf_(&m, &n, a, &lda, u, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero matrix info");
        ASSERT_EQ_DBL(grow, 1.0, 0.0, "zero matrix growth");
    }

    TEST_CASE("non-positive dimensions allow null-safe quick returns");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        int ldu = 1;
        double grow = -2.0;
        int info = -7;

        zgrowf_(&m, &n, NULL, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero m info");
        ASSERT_EQ_DBL(grow, 1.0, 0.0, "zero m growth");

        m = 2;
        n = 0;
        lda = 2;
        ldu = 2;
        grow = -3.0;
        info = -8;
        zgrowf_(&m, &n, NULL, &lda, NULL, &ldu, &grow, &info);
        ASSERT_EQ_INT(info, 0, "zero n info");
        ASSERT_EQ_DBL(grow, 1.0, 0.0, "zero n growth");
    }
}

int main(void) {
    srand(42);
    test_zgrowf_basic();
    print_test_summary("zgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
