/* Test for clll_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_clll_basic(void) {
    TEST_SUITE("clll_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float _Complex u[1] = {(0.0F + (0.0F * _Complex_I))};
        int ldu = 1;
        float _Complex v[1] = {(0.0F + (0.0F * _Complex_I))};
        int ldv = 1;
        int info = 99;

        clll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "clll_ negative m returns -1");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1;
        int n = -1;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float _Complex u[1] = {(0.0F + (0.0F * _Complex_I))};
        int ldu = 1;
        float _Complex v[1] = {(0.0F + (0.0F * _Complex_I))};
        int ldv = 1;
        int info = 99;

        clll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -2, "clll_ negative n returns -2");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        float _Complex a[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float _Complex u[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int ldu = 2;
        float _Complex v[1] = {(0.0F + (0.0F * _Complex_I))};
        int ldv = 1;
        int info = 99;

        clll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -4, "clll_ lda check returns -4");
    }

    TEST_CASE("rejects invalid rank");
    {
        int m = 2;
        int n = 3;
        float _Complex a[6] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I)),
                               (0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I)),
                               (0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int lda = 2;
        int r = 3;
        float s[3] = {7.0F, 8.0F, 9.0F};
        float _Complex u[6] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I)),
                               (0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I)),
                               (0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int ldu = 2;
        float _Complex v[9] = {0};
        int ldv = 3;
        int info = 99;

        clll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -5, "clll_ invalid rank returns -5");
    }

    TEST_CASE("zeros first r singular values");
    {
        int m = 3;
        int n = 2;
        float _Complex a[6] = {(1.0F + (1.0F * _Complex_I)), (2.0F + (0.0F * _Complex_I)),
                               (3.0F + (0.0F * _Complex_I)), (4.0F + (0.0F * _Complex_I)),
                               (5.0F + (0.0F * _Complex_I)), (6.0F + (0.0F * _Complex_I))};
        int lda = 3;
        int r = 2;
        float s[3] = {7.0F, 8.0F, 9.0F};
        float _Complex u[6] = {0};
        int ldu = 3;
        float _Complex v[4] = {0};
        int ldv = 2;
        int info = -1;

        clll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "clll_ succeeds for valid inputs");
        ASSERT_EQ_FLT(s[0], 0.0F, 1.0e-6F, "clll_ zeros first singular value");
        ASSERT_EQ_FLT(s[1], 0.0F, 1.0e-6F, "clll_ zeros second singular value");
        ASSERT_EQ_FLT(s[2], 9.0F, 1.0e-6F, "clll_ leaves later singular values untouched");
    }
}

int main(void) {
    srand(42);
    test_clll_basic();
    print_test_summary("clll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
