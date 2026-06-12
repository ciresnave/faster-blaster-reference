/* Deterministic tests for dormr3_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dormr3_basic(void) {
    TEST_SUITE("dormr3_ basic");

    TEST_CASE("Applies an RZ reflector from the right");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int l = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 2;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double c[2] = {1.0, 0.0};
        double work[2] = {0.0, 0.0};

        dtzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        dormr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "dormr3_ returns success");
        ASSERT_EQ_DBL(c[0], -0.6, 1.0e-12, "dormr3_ updates the first column");
        ASSERT_EQ_DBL(c[1], -0.8, 1.0e-12, "dormr3_ updates the second column");
    }

    TEST_CASE("Rejects an invalid side argument");
    {
        char side = 'X';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int l = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 2;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double c[2] = {1.0, 0.0};
        double work[2] = {0.0, 0.0};

        dtzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        dormr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -1, "dormr3_ reports an invalid side argument");
        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dormr3_ leaves the matrix untouched after an argument error");
        ASSERT_EQ_DBL(c[1], 0.0, 0.0, "dormr3_ leaves the trailing column untouched after an argument error");
    }
}

int main(void) {
    srand(42);
    test_dormr3_basic();
    print_test_summary("dormr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
