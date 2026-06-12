/* Test for zlll_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_zlll_basic(void) {
    TEST_SUITE("zlll_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double _Complex u[1] = {(0.0 + (0.0 * _Complex_I))};
        int ldu = 1;
        double _Complex v[1] = {(0.0 + (0.0 * _Complex_I))};
        int ldv = 1;
        int info = 99;

        zlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "zlll_ negative m returns -1");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1;
        int n = -1;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double _Complex u[1] = {(0.0 + (0.0 * _Complex_I))};
        int ldu = 1;
        double _Complex v[1] = {(0.0 + (0.0 * _Complex_I))};
        int ldv = 1;
        int info = 99;

        zlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -2, "zlll_ negative n returns -2");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        double _Complex a[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double _Complex u[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int ldu = 2;
        double _Complex v[1] = {(0.0 + (0.0 * _Complex_I))};
        int ldv = 1;
        int info = 99;

        zlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -4, "zlll_ lda check returns -4");
    }

    TEST_CASE("rejects invalid rank");
    {
        int m = 2;
        int n = 3;
        double _Complex a[6] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)),
                                (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 2;
        int r = 3;
        double s[3] = {7.0, 8.0, 9.0};
        double _Complex u[6] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)),
                                (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int ldu = 2;
        double _Complex v[9] = {0};
        int ldv = 3;
        int info = 99;

        zlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -5, "zlll_ invalid rank returns -5");
    }

    TEST_CASE("zeros first r singular values");
    {
        int m = 3;
        int n = 2;
        double _Complex a[6] = {(1.0 + (1.0 * _Complex_I)), (2.0 + (0.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)),
                                (4.0 + (0.0 * _Complex_I)), (5.0 + (0.0 * _Complex_I)), (6.0 + (0.0 * _Complex_I))};
        int lda = 3;
        int r = 2;
        double s[3] = {7.0, 8.0, 9.0};
        double _Complex u[6] = {0};
        int ldu = 3;
        double _Complex v[4] = {0};
        int ldv = 2;
        int info = -1;

        zlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "zlll_ succeeds for valid inputs");
        ASSERT_EQ_DBL(s[0], 0.0, 1.0e-12, "zlll_ zeros first singular value");
        ASSERT_EQ_DBL(s[1], 0.0, 1.0e-12, "zlll_ zeros second singular value");
        ASSERT_EQ_DBL(s[2], 9.0, 1.0e-12, "zlll_ leaves later singular values untouched");
    }
}

int main(void) {
    srand(42);
    test_zlll_basic();
    print_test_summary("zlll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
