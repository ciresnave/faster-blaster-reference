/* Deterministic tests for zunmrq_. */
#include "../test_common.h"

extern void zunmrq_(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);

static void test_zunmrq_basic(void) {
    TEST_SUITE("zunmrq_ basic");

    TEST_CASE("Rejects k larger than order");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 2;
        int lda = 2;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "zunmrq_ rejects k > nq");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = -1;
        int info = -1;
        double _Complex a[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmrq_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zunmrq_ workspace query returns positive size");
    }

    TEST_CASE("k zero leaves matrix unchanged");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[2] = {2.0 + 0.0 * _Complex_I, 3.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmrq_ accepts k=0");
        ASSERT_EQ_DBL(creal(c[0]), 2.0, 1.0e-12, "zunmrq_ preserves first entry real part when k=0");
        ASSERT_EQ_DBL(creal(c[1]), 3.0, 1.0e-12, "zunmrq_ preserves second entry real part when k=0");
    }

    TEST_CASE("Single reflector updates a row from the right");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[2] = {1.0 + 0.0 * _Complex_I, -1.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex c[2] = {2.0 + 0.0 * _Complex_I, 3.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmrq_ applies one reflector");
        ASSERT_EQ_DBL(creal(c[0]), -3.0, 1.0e-12, "zunmrq_ updates first entry real part");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zunmrq_ updates first entry imaginary part");
        ASSERT_EQ_DBL(creal(c[1]), -2.0, 1.0e-12, "zunmrq_ updates second entry real part");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zunmrq_ updates second entry imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zunmrq_basic();
    print_test_summary("zunmrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
