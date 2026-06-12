/* Deterministic tests for cunmr3_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cunmr3_basic(void) {
    TEST_SUITE("cunmr3_ basic");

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
        cunmr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "cunmr3_ returns success");
        ASSERT_EQ_FLT(crealf(c[0]), -0.6F, 1.0e-5F, "cunmr3_ updates the first column real part");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "cunmr3_ keeps the first column imaginary part zero");
        ASSERT_EQ_FLT(crealf(c[1]), -0.8F, 1.0e-5F, "cunmr3_ updates the second column real part");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-5F, "cunmr3_ keeps the second column imaginary part zero");
    }

    TEST_CASE("Rejects an invalid transpose argument");
    {
        char side = 'R';
        char trans = 'T';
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
        cunmr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -2, "cunmr3_ reports an invalid transpose argument");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0F, 0.0F, "cunmr3_ leaves the matrix untouched after an argument error");
        ASSERT_EQ_FLT(crealf(c[1]), 0.0F, 0.0F, "cunmr3_ leaves the trailing column untouched after an argument error");
    }
}

int main(void) {
    srand(42);
    test_cunmr3_basic();
    print_test_summary("cunmr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
