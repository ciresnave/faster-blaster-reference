/* Tests for zunmql_ - complex double-precision apply Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void zunmql_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);

static void test_zunmql_basic(void) {
    TEST_SUITE("zunmql_ basic");

    TEST_CASE("m=0 quick return");
    {
        char side = 'L', trans = 'N';
        int m = 0, n = 0, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        zunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, NULL, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmql_: m=0 info");
    }

    TEST_CASE("k=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 1, k = 0, lda = 2, ldc = 2, lwork = 1, info = -1;
        double _Complex C[2] = {(3.0 + 1.0 * _Complex_I), (7.0 + 2.0 * _Complex_I)};
        zunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmql_: k=0 info");
        ASSERT_EQ_DBL(__real__ C[0], 3.0, 1.0e-12, "zunmql_: k=0 C(0) real");
        ASSERT_EQ_DBL(__real__ C[1], 7.0, 1.0e-12, "zunmql_: k=0 C(1) real");
    }

    TEST_CASE("n=1 m=1 trivial");
    {
        char side = 'L', trans = 'N';
        int m = 1, n = 1, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        double _Complex C[1] = {(5.0 + 0.0 * _Complex_I)};
        zunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmql_: 1x1 info");
        ASSERT_EQ_DBL(__real__ C[0], 5.0, 1.0e-12, "zunmql_: 1x1 C real");
    }
}

int main(void) {
    srand(42);
    test_zunmql_basic();
    print_test_summary("zunmql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
