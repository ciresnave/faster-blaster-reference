/* Test for zunmbr_. */
#include "../test_common.h"

extern void zunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);

static void test_zunmbr_basic(void) {
    TEST_SUITE("zunmbr_ basic");
    TEST_CASE("rejects invalid trans");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'T';
        int m = 1;
        int n = 1;
        int k = 1;
        double _Complex a[1] = {1.0};
        int lda = 1;
        double _Complex tau[1] = {0.0};
        double _Complex c[1] = {1.0};
        int ldc = 1;
        double _Complex work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "zunmbr_: invalid trans gives info=-3");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[4] = {0.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex c[4] = {0.0};
        int ldc = 2;
        double _Complex work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: workspace query returns info=0");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zunmbr_: workspace query returns positive work size");
    }

    TEST_CASE("zero tau leaves matrix unchanged");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[4] = {1.0, 0.0, 0.0, 1.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex c[4] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I, 5.0 + 6.0 * _Complex_I,
                                7.0 + 8.0 * _Complex_I};
        int ldc = 2;
        double _Complex work_query[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_query, &lwork, &info);
        lwork = (int)creal(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        double _Complex work[2] = {0.0, 0.0};
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: zero tau returns info=0");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 1e-12, "zunmbr_: C[0,0].real unchanged");
        ASSERT_EQ_DBL(cimag(c[0]), 2.0, 1e-12, "zunmbr_: C[0,0].imag unchanged");
        ASSERT_EQ_DBL(creal(c[3]), 7.0, 1e-12, "zunmbr_: C[1,1].real unchanged");
        ASSERT_EQ_DBL(cimag(c[3]), 8.0, 1e-12, "zunmbr_: C[1,1].imag unchanged");
    }
}

int main(void) {
    srand(42);
    test_zunmbr_basic();
    print_test_summary("zunmbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
