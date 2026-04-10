/* Test for dormbr_. */
#include "../test_common.h"

extern void dormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);

static void test_dormbr_basic(void) {
    TEST_SUITE("dormbr_ basic");
    TEST_CASE("rejects invalid trans");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'X';
        int m = 1;
        int n = 1;
        int k = 1;
        double a[1] = {1.0};
        int lda = 1;
        double tau[1] = {0.0};
        double c[1] = {1.0};
        int ldc = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "dormbr_: invalid trans gives info=-3");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int k = 1;
        double a[9] = {0.0};
        int lda = 3;
        double tau[1] = {0.0};
        double c[6] = {0.0};
        int ldc = 3;
        double work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: workspace query returns info=0");
        ASSERT_TRUE(work[0] >= 1.0, "dormbr_: workspace query returns positive work size");
    }

    TEST_CASE("zero tau leaves matrix unchanged");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[4] = {1.0, 0.0, 0.0, 1.0};
        int lda = 2;
        double tau[1] = {0.0};
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        int ldc = 2;
        double work_query[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_query, &lwork, &info);
        lwork = (int)work_query[0];
        if (lwork < 1) {
            lwork = 1;
        }
        double work[2] = {0.0, 0.0};
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: zero tau returns info=0");
        ASSERT_EQ_DBL(c[0], 1.0, 1e-12, "dormbr_: C[0,0] unchanged");
        ASSERT_EQ_DBL(c[1], 2.0, 1e-12, "dormbr_: C[1,0] unchanged");
        ASSERT_EQ_DBL(c[2], 3.0, 1e-12, "dormbr_: C[0,1] unchanged");
        ASSERT_EQ_DBL(c[3], 4.0, 1e-12, "dormbr_: C[1,1] unchanged");
    }
}

int main(void) {
    srand(42);
    test_dormbr_basic();
    print_test_summary("dormbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
