/* Tests for cunmql_ - complex single-precision apply Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void cunmql_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);

static void test_cunmql_basic(void) {
    TEST_SUITE("cunmql_ basic");

    TEST_CASE("m=0 quick return");
    {
        char side = 'L', trans = 'N';
        int m = 0, n = 0, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        cunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, NULL, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmql_: m=0 info");
    }

    TEST_CASE("k=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 1, k = 0, lda = 2, ldc = 2, lwork = 1, info = -1;
        float _Complex C[2] = {(3.0F + 1.0F * _Complex_I), (7.0F + 2.0F * _Complex_I)};
        cunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmql_: k=0 info");
        ASSERT_EQ_FLT(__real__ C[0], 3.0F, 1.0e-6F, "cunmql_: k=0 C(0) real");
        ASSERT_EQ_FLT(__real__ C[1], 7.0F, 1.0e-6F, "cunmql_: k=0 C(1) real");
    }

    TEST_CASE("n=1 m=1 trivial");
    {
        char side = 'L', trans = 'N';
        int m = 1, n = 1, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        float _Complex C[1] = {(5.0F + 0.0F * _Complex_I)};
        cunmql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmql_: 1x1 info");
        ASSERT_EQ_FLT(__real__ C[0], 5.0F, 1.0e-6F, "cunmql_: 1x1 C real");
    }
}

int main(void) {
    srand(42);
    test_cunmql_basic();
    print_test_summary("cunmql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
