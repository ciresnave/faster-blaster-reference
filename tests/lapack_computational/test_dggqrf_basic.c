/* Deterministic tests for dggqrf_. */
#include "../test_common.h"

#include <math.h>

extern void dggqrf_(int *n, int *m, int *p, double *a, int *lda, double *taua, double *b, int *ldb, double *taub,
                    double *work, int *lwork, int *info);

static void test_dggqrf_basic(void) {
    TEST_SUITE("dggqrf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int n = -1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double taua[1] = {0.0};
        double b[1] = {0.0};
        double taub[1] = {0.0};
        double work[1] = {0.0};

        dggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dggqrf_ rejects negative n");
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
        double a[2] = {0.0, 0.0};
        double taua[1] = {0.0};
        double b[2] = {0.0, 0.0};
        double taub[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "dggqrf_ rejects ldb < n");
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
        double a[1] = {0.0};
        double taua[1] = {0.0};
        double b[1] = {0.0};
        double taub[1] = {0.0};
        double work[1] = {0.0};

        dggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dggqrf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggqrf_ workspace query returns positive size");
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
        double a[1] = {2.0};
        double taua[1] = {0.0};
        double b[1] = {3.0};
        double taub[1] = {0.0};
        double work[8] = {0.0};

        dggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dggqrf_ factors 1x1 pair");
        ASSERT_EQ_DBL(fabs(a[0]), 2.0, 1.0e-12, "dggqrf_ preserves |A(1,1)|");
        ASSERT_EQ_DBL(fabs(b[0]), 3.0, 1.0e-12, "dggqrf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_dggqrf_basic();
    print_test_summary("dggqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
