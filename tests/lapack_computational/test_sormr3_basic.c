/* Deterministic tests for sormr3_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sormr3_basic(void) {
    TEST_SUITE("sormr3_ basic");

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
        sormr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "sormr3_ returns success");
        ASSERT_EQ_FLT(c[0], -0.6F, 1.0e-5F, "sormr3_ updates the first column");
        ASSERT_EQ_FLT(c[1], -0.8F, 1.0e-5F, "sormr3_ updates the second column");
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
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float c[2] = {1.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};

        stzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        sormr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -1, "sormr3_ reports an invalid side argument");
        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "sormr3_ leaves the matrix untouched after an argument error");
        ASSERT_EQ_FLT(c[1], 0.0F, 0.0F, "sormr3_ leaves the trailing column untouched after an argument error");
    }
}

int main(void) {
    srand(42);
    test_sormr3_basic();
    print_test_summary("sormr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
