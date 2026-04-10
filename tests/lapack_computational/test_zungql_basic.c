/* Tests for zungql_ - complex double-precision generate Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static void test_zungql_basic(void) {
    TEST_SUITE("zungql_ basic");

    TEST_CASE("n=0 quick return");
    {
        int m = 0, n = 0, k = 0, lda = 1, lwork = 1, info = -1;
        zungql_(&m, &n, &k, NULL, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungql_: n=0 info");
    }

    TEST_CASE("k=0 generates identity");
    {
        int m = 2, n = 2, k = 0, lda = 2, lwork = 1, info = -1;
        double _Complex A[4] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I),
                                (0.0 + 0.0 * _Complex_I)};
        zungql_(&m, &n, &k, A, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungql_: k=0 info");
        ASSERT_EQ_DBL(__real__ A[0], 1.0, 1.0e-12, "zungql_: A(0,0) real=1");
        ASSERT_EQ_DBL(__imag__ A[0], 0.0, 1.0e-12, "zungql_: A(0,0) imag=0");
        ASSERT_EQ_DBL(__real__ A[3], 1.0, 1.0e-12, "zungql_: A(1,1) real=1");
        ASSERT_EQ_DBL(__real__ A[1], 0.0, 1.0e-12, "zungql_: A(1,0) real=0");
    }

    TEST_CASE("n=1 m=1 identity");
    {
        int m = 1, n = 1, k = 0, lda = 1, lwork = 1, info = -1;
        double _Complex A[1] = {(99.0 + 0.0 * _Complex_I)};
        zungql_(&m, &n, &k, A, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungql_: 1x1 info");
        ASSERT_EQ_DBL(__real__ A[0], 1.0, 1.0e-12, "zungql_: 1x1 A=1");
    }
}

int main(void) {
    srand(42);
    test_zungql_basic();
    print_test_summary("zungql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
