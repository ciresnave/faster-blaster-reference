/* Deterministic tests for zggqrf_. */
#include "../test_common.h"

#include <math.h>

extern void zggqrf_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b,
                    int *ldb, double _Complex *taub, double _Complex *work, int *lwork, int *info);

static void test_zggqrf_basic(void) {
    TEST_SUITE("zggqrf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int n = -1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zggqrf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than n");
    {
        int n = 2;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 2;
        int lwork = 4;
        int info = 0;
        double _Complex a[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                       0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "zggqrf_ rejects lda < n");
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
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zggqrf_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zggqrf_ workspace query returns positive size");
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
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0.0 + (0.0 * _Complex_I)};

        zggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zggqrf_ factors 1x1 pair");
        ASSERT_EQ_DBL(cabs(a[0]), 2.0, 1.0e-12, "zggqrf_ preserves |A(1,1)|");
        ASSERT_EQ_DBL(cabs(b[0]), 3.0, 1.0e-12, "zggqrf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_zggqrf_basic();
    print_test_summary("zggqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}