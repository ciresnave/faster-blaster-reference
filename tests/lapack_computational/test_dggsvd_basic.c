/* Deterministic tests for dggsvd_. */
#include "../test_common.h"
#include <stdlib.h>

extern void dggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda,
                    double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv,
                    double *q, int *ldq, double *work, int *iwork, int *info);

static void test_dggsvd_basic(void) {
    TEST_SUITE("dggsvd_ basic");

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
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {0.0};
        double b[1] = {0.0};
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};

        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -4, "dggsvd_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -5, "dggsvd_ rejects negative n");

        n = 1;
        p = -1;
        info = 0;
        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -6, "dggsvd_ rejects negative p");
    }

    TEST_CASE("Zero-norm column yields zero alpha and beta");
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
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {0.0};
        double b[1] = {0.0};
        double alpha[1] = {-1.0};
        double beta[1] = {-1.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};

        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvd_ accepts zero column norms");
        ASSERT_EQ_INT(k, 0, "dggsvd_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "dggsvd_ sets l to min(n,p) for zero column norms");
        ASSERT_EQ_DBL(alpha[0], 0.0, 1.0e-12, "dggsvd_ sets alpha to zero for zero column norms");
        ASSERT_EQ_DBL(beta[0], 0.0, 1.0e-12, "dggsvd_ sets beta to zero for zero column norms");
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
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {3.0};
        double b[1] = {4.0};
        double alpha[1] = {0.0};
        double beta[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};

        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvd_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "dggsvd_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "dggsvd_ fallback sets l to min(n,p)");
        ASSERT_EQ_DBL(alpha[0], 0.6, 1.0e-12, "dggsvd_ alpha uses Euclidean column norm of A");
        ASSERT_EQ_DBL(beta[0], 0.8, 1.0e-12, "dggsvd_ beta uses Euclidean column norm of B");
        ASSERT_EQ_DBL(u[0], 1.0, 1.0e-12, "dggsvd_ fills U with identity");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0e-12, "dggsvd_ fills V with identity");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dggsvd_ fills Q with identity");
    }

    TEST_CASE("Second column ignores B once column index exceeds p");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        int m = 1;
        int n = 2;
        int p = 1;
        int k = -1;
        int l = -1;
        int lda = 1;
        int ldb = 1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[2] = {3.0, 5.0};
        double b[2] = {4.0, 99.0};
        double alpha[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        double work[2] = {0.0, 0.0};

        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvd_ two-column case succeeds");
        ASSERT_EQ_INT(l, 1, "dggsvd_ keeps l at min(n,p) for two-column case");
        ASSERT_EQ_DBL(alpha[0], 0.6, 1.0e-12, "dggsvd_ first alpha uses both A and B norms");
        ASSERT_EQ_DBL(beta[0], 0.8, 1.0e-12, "dggsvd_ first beta uses both A and B norms");
        ASSERT_EQ_DBL(alpha[1], 1.0, 1.0e-12, "dggsvd_ second alpha uses only A once column exceeds p");
        ASSERT_EQ_DBL(beta[1], 0.0, 1.0e-12, "dggsvd_ second beta ignores B once column exceeds p");
    }
}

int main(void) {
    srand(42);
    test_dggsvd_basic();
    print_test_summary("dggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
