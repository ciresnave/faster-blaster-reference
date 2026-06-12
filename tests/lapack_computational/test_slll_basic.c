/* Test for slll_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slll_(int *m, int *n, float *a, int *lda, int *r, float *s, float *u, int *ldu, float *v, int *ldv,
                  int *info);

static void test_slll_basic(void) {
    TEST_SUITE("slll_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        float a[1] = {0.0F};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float u[1] = {0.0F};
        int ldu = 1;
        float v[1] = {0.0F};
        int ldv = 1;
        int info = 99;

        slll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "slll_ negative m returns -1");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1;
        int n = -1;
        float a[1] = {0.0F};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float u[1] = {0.0F};
        int ldu = 1;
        float v[1] = {0.0F};
        int ldv = 1;
        int info = 99;

        slll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -2, "slll_ negative n returns -2");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        int r = 0;
        float s[1] = {7.0F};
        float u[2] = {0.0F, 0.0F};
        int ldu = 2;
        float v[1] = {0.0F};
        int ldv = 1;
        int info = 99;

        slll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -4, "slll_ lda check returns -4");
    }

    TEST_CASE("rejects invalid rank");
    {
        int m = 2;
        int n = 3;
        float a[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int lda = 2;
        int r = 3;
        float s[3] = {7.0F, 8.0F, 9.0F};
        float u[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldu = 2;
        float v[9] = {0.0F};
        int ldv = 3;
        int info = 99;

        slll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -5, "slll_ invalid rank returns -5");
    }

    TEST_CASE("zeros first r singular values");
    {
        int m = 3;
        int n = 2;
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        int lda = 3;
        int r = 2;
        float s[3] = {7.0F, 8.0F, 9.0F};
        float u[6] = {0.0F};
        int ldu = 3;
        float v[4] = {0.0F};
        int ldv = 2;
        int info = -1;

        slll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "slll_ succeeds for valid inputs");
        ASSERT_EQ_FLT(s[0], 0.0F, 1.0e-6F, "slll_ zeros first singular value");
        ASSERT_EQ_FLT(s[1], 0.0F, 1.0e-6F, "slll_ zeros second singular value");
        ASSERT_EQ_FLT(s[2], 9.0F, 1.0e-6F, "slll_ leaves later singular values untouched");
    }
}

int main(void) {
    srand(42);
    test_slll_basic();
    print_test_summary("slll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
