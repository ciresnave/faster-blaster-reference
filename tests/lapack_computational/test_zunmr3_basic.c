/* Deterministic tests for zunmr3_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zunmr3_basic(void) {
    TEST_SUITE("zunmr3_ basic");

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
        double _Complex a[2] = {cset(3.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[1] = {cset(0.0, 0.0)};
        double _Complex c[2] = {cset(1.0, 0.0), cset(0.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        ztzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        zunmr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "zunmr3_ returns success");
        ASSERT_EQ_DBL(creal(c[0]), -0.6, 1.0e-12, "zunmr3_ updates the first column real part");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zunmr3_ keeps the first column imaginary part zero");
        ASSERT_EQ_DBL(creal(c[1]), -0.8, 1.0e-12, "zunmr3_ updates the second column real part");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zunmr3_ keeps the second column imaginary part zero");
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
        double _Complex a[2] = {cset(3.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[1] = {cset(0.0, 0.0)};
        double _Complex c[2] = {cset(1.0, 0.0), cset(0.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        ztzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        zunmr3_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -2, "zunmr3_ reports an invalid transpose argument");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 0.0, "zunmr3_ leaves the matrix untouched after an argument error");
        ASSERT_EQ_DBL(creal(c[1]), 0.0, 0.0, "zunmr3_ leaves the trailing column untouched after an argument error");
    }
}

int main(void) {
    srand(42);
    test_zunmr3_basic();
    print_test_summary("zunmr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
