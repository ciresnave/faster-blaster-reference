/* Deterministic tests for cggqrf_. */
#include "../test_common.h"

#include <math.h>

extern void cggqrf_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b,
                    int *ldb, float _Complex *taub, float _Complex *work, int *lwork, int *info);

static void test_cggqrf_basic(void) {
    TEST_SUITE("cggqrf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int n = -1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cggqrf_ rejects negative n");
    }

    TEST_CASE("Rejects ldb smaller than n");
    {
        int n = 2;
        int m = 1;
        int p = 1;
        int lda = 2;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        float _Complex a[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                      0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        cggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "cggqrf_ rejects ldb < n");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int n = 1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cggqrf_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cggqrf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int n = 1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0.0F + (0.0F * _Complex_I)};

        cggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cggqrf_ factors 1x1 pair");
        ASSERT_EQ_FLT(cabsf(a[0]), 2.0F, 1.0e-6F, "cggqrf_ preserves |A(1,1)|");
        ASSERT_EQ_FLT(cabsf(b[0]), 3.0F, 1.0e-6F, "cggqrf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_cggqrf_basic();
    print_test_summary("cggqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}