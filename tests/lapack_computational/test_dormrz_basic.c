/* Deterministic tests for dormrz_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dormrz_basic(void) {
    TEST_SUITE("dormrz_ basic");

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
        dormrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dormrz_ returns success");
        ASSERT_EQ_DBL(c[0], -0.6, 1.0e-12, "dormrz_ updates the first column");
        ASSERT_EQ_DBL(c[1], -0.8, 1.0e-12, "dormrz_ updates the second column");
    }

    TEST_CASE("Reports workspace size on query without modifying the matrix");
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
        int query = -1;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double c[2] = {1.0, 0.0};
        double work[2] = {0.0, 0.0};

        dtzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        dormrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &query, &info);

        ASSERT_EQ_INT(info, 0, "dormrz_ accepts a workspace query");
        ASSERT_EQ_DBL(work[0], 1.0, 0.0, "dormrz_ reports the required workspace size");
        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dormrz_ leaves the matrix untouched on query");
        ASSERT_EQ_DBL(c[1], 0.0, 0.0, "dormrz_ leaves the trailing column untouched on query");
    }
}

int main(void) {
    srand(42);
    test_dormrz_basic();
    print_test_summary("dormrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
