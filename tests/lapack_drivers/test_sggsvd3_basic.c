#include "../test_common.h"
#include <stdlib.h>

extern void sggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda,
                     float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv,
                     float *q, int *ldq, float *work, int *lwork, int *iwork, int *info);

static void test_sggsvd3_basic(void) {
    TEST_SUITE("sggsvd3_ basic");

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
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, -4, "sggsvd3_ rejects negative m");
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
        float a[1] = {1.0F};
        float b[1] = {1.0F};
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[1] = {0.0F};

        sggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sggsvd3_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0F, "sggsvd3_ reports a nontrivial workspace size");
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
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q,
                 &ldq, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvd3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "sggsvd3_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "sggsvd3_ fallback sets l to min(n,p)");
        ASSERT_EQ_FLT(alpha[0], 0.6F, 1.0e-6F, "sggsvd3_ alpha uses Euclidean column norm of A");
        ASSERT_EQ_FLT(beta[0], 0.8F, 1.0e-6F, "sggsvd3_ beta uses Euclidean column norm of B");
        ASSERT_EQ_FLT(u[0], 1.0F, 1.0e-6F, "sggsvd3_ fills U with identity");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0e-6F, "sggsvd3_ fills V with identity");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "sggsvd3_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_sggsvd3_basic();
    print_test_summary("sggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}