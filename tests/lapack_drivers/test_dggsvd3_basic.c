#include "../test_common.h"
#include <stdlib.h>

extern void dggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a,
                     int *lda, double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v,
                     int *ldv, double *q, int *ldq, double *work, int *lwork, int *iwork, int *info);

static void test_dggsvd3_basic(void) {
    TEST_SUITE("dggsvd3_ basic");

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
        int lwork = 4;
        int iwork[1] = {0};
        int info = 0;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, -4, "dggsvd3_ rejects negative m");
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
        double a[1] = {1.0};
        double b[1] = {1.0};
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};

        dggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dggsvd3_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0, "dggsvd3_ reports a nontrivial workspace size");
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
        int lwork = 4;
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {3.0};
        double b[1] = {4.0};
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvd3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "dggsvd3_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "dggsvd3_ fallback sets l to min(n,p)");
        ASSERT_EQ_DBL(alpha[0], 0.6, 1.0e-12, "dggsvd3_ alpha uses Euclidean column norm of A");
        ASSERT_EQ_DBL(beta[0], 0.8, 1.0e-12, "dggsvd3_ beta uses Euclidean column norm of B");
        ASSERT_EQ_DBL(u[0], 1.0, 1.0e-12, "dggsvd3_ fills U with identity");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0e-12, "dggsvd3_ fills V with identity");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dggsvd3_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_dggsvd3_basic();
    print_test_summary("dggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}