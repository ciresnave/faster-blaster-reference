/* Deterministic tests for cggrqf_. */
#include "../test_common.h"

#include <math.h>

extern void cggrqf_(int *m, int *p, int *n, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b,
                    int *ldb, float _Complex *taub, float _Complex *work, int *lwork, int *info);

static void test_cggrqf_basic(void) {
    TEST_SUITE("cggrqf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cggrqf_ rejects negative m");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        float _Complex a[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                      0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        cggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "cggrqf_ rejects lda < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cggrqf_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cggrqf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex taua[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex taub[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0.0F + (0.0F * _Complex_I)};

        cggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cggrqf_ factors 1x1 pair");
        ASSERT_EQ_FLT(cabsf(a[0]), 2.0F, 1.0e-6F, "cggrqf_ preserves |A(1,1)|");
        ASSERT_EQ_FLT(cabsf(b[0]), 3.0F, 1.0e-6F, "cggrqf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_cggrqf_basic();
    print_test_summary("cggrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}