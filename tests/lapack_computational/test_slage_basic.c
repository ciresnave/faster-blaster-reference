/* Test for slage_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slage_(int *m, int *n, float *l, int *ldl, float *u, int *ldu, float *a, int *lda, int *info);

static void test_slage_basic(void) {
    TEST_SUITE("slage_ basic");

    TEST_CASE("validates m n ldl ldu and lda");
    {
        int m = -1;
        int n = 1;
        int ldl = 1;
        int ldu = 1;
        int lda = 1;
        int info = -1;
        float l[1] = {1.0F};
        float u[1] = {2.0F};
        float a[1] = {3.0F};

        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-1, info, "slage_ negative m info");

        m = 1;
        n = -1;
        info = -1;
        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-2, info, "slage_ negative n info");

        n = 1;
        ldl = 0;
        info = -1;
        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-4, info, "slage_ short ldl info");

        ldl = 1;
        ldu = 0;
        info = -1;
        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-6, info, "slage_ short ldu info");

        ldu = 1;
        lda = 0;
        info = -1;
        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);
        ASSERT_EQ_INT(-8, info, "slage_ short lda info");
        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "slage_ preserves output on validation failure");
    }

    TEST_CASE("zero-size input succeeds without touching output");
    {
        int m = 0;
        int n = 3;
        int ldl = 0;
        int ldu = 0;
        int lda = 0;
        int info = -1;
        float l[1] = {1.0F};
        float u[1] = {2.0F};
        float a[2] = {3.0F, 4.0F};

        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "slage_ zero-size info");
        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "slage_ zero-size preserves a[0]");
        ASSERT_EQ_FLT(a[1], 4.0F, 0.0F, "slage_ zero-size preserves a[1]");
    }

    TEST_CASE("forms A = L * U for a small rectangular product");
    {
        int m = 2;
        int n = 3;
        int ldl = 2;
        int ldu = 2;
        int lda = 2;
        int info = -1;
        float l[4] = {1.0f, 3.0f, 2.0f, 4.0f};
        float u[6] = {5.0f, 8.0f, 6.0f, 9.0f, 7.0f, 10.0f};
        float a[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        const float expected[6] = {21.0f, 47.0f, 24.0f, 54.0f, 27.0f, 61.0f};

        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "slage_ multiply returns success");
        ASSERT_TRUE(compare_float_array(a, expected, 6, 1.0e-6f), "slage_ forms the product matrix");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int ldl = 2;
        int ldu = 2;
        int lda = 1;
        int info = -1;
        float l[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float u[2] = {2.0f, 3.0f};
        float a[2] = {9.0f, 9.0f};

        slage_(&m, &n, l, &ldl, u, &ldu, a, &lda, &info);

        ASSERT_EQ_INT(-8, info, "slage_ reports invalid lda");
        ASSERT_EQ_FLT(a[0], 9.0f, 0.0f, "slage_ leaves output untouched after lda error");
        ASSERT_EQ_FLT(a[1], 9.0f, 0.0f, "slage_ leaves trailing output untouched after lda error");
    }
}

int main(void) {
    srand(42);
    test_slage_basic();
    print_test_summary("slage_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
