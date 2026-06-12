/* Deterministic tests for cunmrz_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cunmrz_basic(void) {
    TEST_SUITE("cunmrz_ basic");

    TEST_CASE("Applies a complex RZ reflector from the right");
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
        float _Complex a[2] = {csetf(3.0F, 0.0F), csetf(4.0F, 0.0F)};
        float _Complex tau[1] = {csetf(0.0F, 0.0F)};
        float _Complex c[2] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        ctzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        cunmrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunmrz_ returns success");
        ASSERT_EQ_FLT(crealf(c[0]), -0.6F, 1.0e-5F, "cunmrz_ updates the first column real part");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "cunmrz_ keeps the first column imaginary part zero");
        ASSERT_EQ_FLT(crealf(c[1]), -0.8F, 1.0e-5F, "cunmrz_ updates the second column real part");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-5F, "cunmrz_ keeps the second column imaginary part zero");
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
        float _Complex a[2] = {csetf(3.0F, 0.0F), csetf(4.0F, 0.0F)};
        float _Complex tau[1] = {csetf(0.0F, 0.0F)};
        float _Complex c[2] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        ctzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        cunmrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &query, &info);

        ASSERT_EQ_INT(info, 0, "cunmrz_ accepts a workspace query");
        ASSERT_EQ_FLT(crealf(work[0]), 1.0F, 0.0F, "cunmrz_ reports the required workspace size real part");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "cunmrz_ reports the required workspace size imaginary part");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0F, 0.0F, "cunmrz_ leaves the first column untouched on query");
        ASSERT_EQ_FLT(crealf(c[1]), 0.0F, 0.0F, "cunmrz_ leaves the second column untouched on query");
    }
}

int main(void) {
    srand(42);
    test_cunmrz_basic();
    print_test_summary("cunmrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
