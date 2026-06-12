/* Deterministic tests for sggsvd_. */
#include "../test_common.h"
#include <stdlib.h>

extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda,
                    float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q,
                    int *ldq, float *work, int *iwork, int *info);

static void test_sggsvd_basic(void) {
    TEST_SUITE("sggsvd_ basic");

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
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[1] = {0.0F};

        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -4, "sggsvd_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -5, "sggsvd_ rejects negative n");

        n = 1;
        p = -1;
        info = 0;
        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);
        ASSERT_EQ_INT(info, -6, "sggsvd_ rejects negative p");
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
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float alpha[1] = {-1.0F};
        float beta[1] = {-1.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[1] = {0.0F};

        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvd_ accepts zero column norms");
        ASSERT_EQ_INT(k, 0, "sggsvd_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "sggsvd_ sets l to min(n,p) for zero column norms");
        ASSERT_EQ_FLT(alpha[0], 0.0F, 1.0e-6F, "sggsvd_ sets alpha to zero for zero column norms");
        ASSERT_EQ_FLT(beta[0], 0.0F, 1.0e-6F, "sggsvd_ sets beta to zero for zero column norms");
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
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[1] = {0.0F};

        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvd_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "sggsvd_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "sggsvd_ fallback sets l to min(n,p)");
        ASSERT_EQ_FLT(alpha[0], 0.6F, 1.0e-6F, "sggsvd_ alpha uses Euclidean column norm of A");
        ASSERT_EQ_FLT(beta[0], 0.8F, 1.0e-6F, "sggsvd_ beta uses Euclidean column norm of B");
        ASSERT_EQ_FLT(u[0], 1.0F, 1.0e-6F, "sggsvd_ fills U with identity");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0e-6F, "sggsvd_ fills V with identity");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "sggsvd_ fills Q with identity");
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
        float a[2] = {3.0F, 5.0F};
        float b[2] = {4.0F, 99.0F};
        float alpha[2] = {0.0F, 0.0F};
        float beta[2] = {0.0F, 0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};

        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvd_ two-column case succeeds");
        ASSERT_EQ_INT(l, 1, "sggsvd_ keeps l at min(n,p) for two-column case");
        ASSERT_EQ_FLT(alpha[0], 0.6F, 1.0e-6F, "sggsvd_ first alpha uses both A and B norms");
        ASSERT_EQ_FLT(beta[0], 0.8F, 1.0e-6F, "sggsvd_ first beta uses both A and B norms");
        ASSERT_EQ_FLT(alpha[1], 1.0F, 1.0e-6F, "sggsvd_ second alpha uses only A once column exceeds p");
        ASSERT_EQ_FLT(beta[1], 0.0F, 1.0e-6F, "sggsvd_ second beta ignores B once column exceeds p");
    }
}

int main(void) {
    srand(42);
    test_sggsvd_basic();
    print_test_summary("sggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
