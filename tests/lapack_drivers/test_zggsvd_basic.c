#include "../test_common.h"
#include <stdlib.h>

extern void zggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *alpha, double *beta, double _Complex *u, int *ldu,
                    double _Complex *v, int *ldv, double _Complex *q, int *ldq, double _Complex *work, int *lwork,
                    double *rwork, int *iwork, int *info);

static void test_zggsvd_basic(void) {
    TEST_SUITE("zggsvd_ basic");

    TEST_CASE("Input validation");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        int m = -1;
        int n = 1;
        int p = 1;
        int k = 0;
        int l = 0;
        int lda = 1;
        int ldb = 1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 1;
        int lwork = 3;
        int iwork[1] = {0};
        int info = 0;
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double rwork[8] = {0.0};
        double _Complex a[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex b[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex u[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex v[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex q[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex work[3] = {0.0 + (0.0 * (_Complex_I)), 0.0 + (0.0 * (_Complex_I)), 0.0 + (0.0 * (_Complex_I))};

        zggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(-4, info, "zggsvd_ rejects negative m");
    }

    TEST_CASE("Workspace query");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        int m = 1;
        int n = 1;
        int p = 1;
        int k = -1;
        int l = -1;
        int lda = 1;
        int ldb = 1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 1;
        int lwork = -1;
        int iwork[1] = {0};
        int info = -1;
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double rwork[8] = {0.0};
        double _Complex a[1] = {1.0 + (0.0 * (_Complex_I))};
        double _Complex b[1] = {1.0 + (0.0 * (_Complex_I))};
        double _Complex u[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex v[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex q[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex work[1] = {0.0 + (0.0 * (_Complex_I))};

        zggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "zggsvd_ workspace query succeeds");
        ASSERT_TRUE(cabs(work[0]) >= 3.0, "zggsvd_ reports nontrivial workspace");
    }

    TEST_CASE("1x1 magnitude ratios and identities");
    {
        char jobu = 'U';
        char jobv = 'V';
        char jobq = 'Q';
        int m = 1;
        int n = 1;
        int p = 1;
        int k = -1;
        int l = -1;
        int lda = 1;
        int ldb = 1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 1;
        int lwork = 3;
        int iwork[1] = {0};
        int info = -1;
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double rwork[8] = {0.0};
        double _Complex a[1] = {3.0 + (4.0 * (_Complex_I))};
        double _Complex b[1] = {4.0 + (3.0 * (_Complex_I))};
        double _Complex u[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex v[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex q[1] = {0.0 + (0.0 * (_Complex_I))};
        double _Complex work[3] = {0.0 + (0.0 * (_Complex_I)), 0.0 + (0.0 * (_Complex_I)), 0.0 + (0.0 * (_Complex_I))};

        zggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "zggsvd_ 1x1 case succeeds");
        ASSERT_EQ_INT(0, k, "zggsvd_ fallback leaves k at zero");
        ASSERT_EQ_INT(1, l, "zggsvd_ fallback sets l to min(n,p)");
        ASSERT_EQ_DBL(alpha[0], 0.7071067811865476, 1.0e-12, "zggsvd_ alpha uses complex magnitudes");
        ASSERT_EQ_DBL(beta[0], 0.7071067811865476, 1.0e-12, "zggsvd_ beta uses complex magnitudes");
        ASSERT_EQ_DBL(creal(u[0]), 1.0, 1.0e-12, "zggsvd_ fills U with identity");
        ASSERT_EQ_DBL(cimag(u[0]), 0.0, 1.0e-12, "zggsvd_ U identity has zero imaginary part");
        ASSERT_EQ_DBL(creal(v[0]), 1.0, 1.0e-12, "zggsvd_ fills V with identity");
        ASSERT_EQ_DBL(creal(q[0]), 1.0, 1.0e-12, "zggsvd_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_zggsvd_basic();
    print_test_summary("zggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
