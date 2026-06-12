/* Deterministic tests for sormrz_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sormrz_basic(void) {
    TEST_SUITE("sormrz_ basic");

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
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float c[2] = {1.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};

        stzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        sormrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sormrz_ returns success");
        ASSERT_EQ_FLT(c[0], -0.6F, 1.0e-5F, "sormrz_ updates the first column");
        ASSERT_EQ_FLT(c[1], -0.8F, 1.0e-5F, "sormrz_ updates the second column");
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
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float c[2] = {1.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};

        stzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        sormrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &query, &info);

        ASSERT_EQ_INT(info, 0, "sormrz_ accepts a workspace query");
        ASSERT_EQ_FLT(work[0], 1.0F, 0.0F, "sormrz_ reports the required workspace size");
        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "sormrz_ leaves the matrix untouched on query");
        ASSERT_EQ_FLT(c[1], 0.0F, 0.0F, "sormrz_ leaves the trailing column untouched on query");
    }
}

int main(void) {
    srand(42);
    test_sormrz_basic();
    print_test_summary("sormrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
