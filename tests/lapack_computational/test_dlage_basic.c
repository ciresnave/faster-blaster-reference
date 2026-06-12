/* Test for dlage_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlage_(int *m, int *n, double *l, int *ldl, double *u, int *ldu, double *a, int *lda, int *info);

static void test_dlage_basic(void) {
    TEST_SUITE("dlage_ basic");

    TEST_CASE("validates m n ldl ldu and lda");
    {
        int m = -1;
        int n = 1;
        int ldl = 1;
        int ldu = 1;
        int lda = 1;
        int info = -1;
        double l[1] = {1.0};
        double u[1] = {2.0};
        double a[1] = {3.0};

        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-1, info, "dlage_ negative m info");

        m = 1;
        n = -1;
        info = -1;
        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-2, info, "dlage_ negative n info");

        n = 1;
        ldl = 0;
        info = -1;
        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-4, info, "dlage_ short ldl info");

        ldl = 1;
        ldu = 0;
        info = -1;
        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-6, info, "dlage_ short ldu info");

        ldu = 1;
        lda = 0;
        info = -1;
        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-8, info, "dlage_ short lda info");
        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlage_ preserves output on validation failure");
    }

    TEST_CASE("zero-size input succeeds without touching output");
    {
        int m = 0;
        int n = 3;
        int ldl = 0;
        int ldu = 0;
        int lda = 0;
        int info = -1;
        double l[1] = {1.0};
        double u[1] = {2.0};
        double a[2] = {3.0, 4.0};

        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dlage_ zero-size info");
        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlage_ zero-size preserves a[0]");
        ASSERT_EQ_DBL(a[1], 4.0, 0.0, "dlage_ zero-size preserves a[1]");
    }

    TEST_CASE("forms A = L * U for a small rectangular product");
    {
        int m = 2;
        int n = 3;
        int ldl = 2;
        int ldu = 2;
        int lda = 2;
        int info = -1;
        double l[4] = {1.0, 3.0, 2.0, 4.0};
        double u[6] = {5.0, 8.0, 6.0, 9.0, 7.0, 10.0};
        double a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        const double expected[6] = {21.0, 47.0, 24.0, 54.0, 27.0, 61.0};

        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dlage_ multiply returns success");
        ASSERT_TRUE(compare_double_array(a, expected, 6, 1.0e-12), "dlage_ forms the product matrix");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int ldl = 2;
        int ldu = 2;
        int lda = 1;
        int info = -1;
        double l[4] = {1.0, 0.0, 0.0, 1.0};
        double u[2] = {2.0, 3.0};
        double a[2] = {9.0, 9.0};

        dlage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(-8, info, "dlage_ reports invalid lda");
        ASSERT_EQ_DBL(a[0], 9.0, 0.0, "dlage_ leaves output untouched after lda error");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "dlage_ leaves trailing output untouched after lda error");
    }
}

int main(void) {
    srand(42);
    test_dlage_basic();
    print_test_summary("dlage_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
