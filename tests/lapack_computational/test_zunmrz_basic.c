/* Deterministic tests for zunmrz_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zunmrz_basic(void) {
    TEST_SUITE("zunmrz_ basic");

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
        zunmrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunmrz_ returns success");
        ASSERT_EQ_DBL(creal(c[0]), -0.6, 1.0e-12, "zunmrz_ updates the first column real part");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zunmrz_ keeps the first column imaginary part zero");
        ASSERT_EQ_DBL(creal(c[1]), -0.8, 1.0e-12, "zunmrz_ updates the second column real part");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zunmrz_ keeps the second column imaginary part zero");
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
        double _Complex a[2] = {cset(3.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[1] = {cset(0.0, 0.0)};
        double _Complex c[2] = {cset(1.0, 0.0), cset(0.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        ztzrzf_(&k, &n, a, &lda, tau, work, &lwork, &info);
        info = -1;
        zunmrz_(&side, &trans, &m, &n, &k, &l, a, &lda, tau, c, &ldc, work, &query, &info);

        ASSERT_EQ_INT(info, 0, "zunmrz_ accepts a workspace query");
        ASSERT_EQ_DBL(creal(work[0]), 1.0, 0.0, "zunmrz_ reports the required workspace size real part");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "zunmrz_ reports the required workspace size imaginary part");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 0.0, "zunmrz_ leaves the first column untouched on query");
        ASSERT_EQ_DBL(creal(c[1]), 0.0, 0.0, "zunmrz_ leaves the second column untouched on query");
    }
}

int main(void) {
    srand(42);
    test_zunmrz_basic();
    print_test_summary("zunmrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
