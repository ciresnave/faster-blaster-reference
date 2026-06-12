#include "../test_common.h"
#include <stdlib.h>

extern void cggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu,
                    float _Complex *v, int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork,
                    float *rwork, int *iwork, int *info);

static void test_cggsvd_basic(void) {
    TEST_SUITE("cggsvd_ basic");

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
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float rwork[8] = {0.0F};
        float _Complex a[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex b[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex u[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex v[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex q[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex work[3] = {0.0F + (0.0F * (_Complex_I)), 0.0F + (0.0F * (_Complex_I)),
                                  0.0F + (0.0F * (_Complex_I))};

        cggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(-4, info, "cggsvd_ rejects negative m");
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
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float rwork[8] = {0.0F};
        float _Complex a[1] = {1.0F + (0.0F * (_Complex_I))};
        float _Complex b[1] = {1.0F + (0.0F * (_Complex_I))};
        float _Complex u[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex v[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex q[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex work[1] = {0.0F + (0.0F * (_Complex_I))};

        cggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "cggsvd_ workspace query succeeds");
        ASSERT_TRUE(cabsf(work[0]) >= 3.0F, "cggsvd_ reports nontrivial workspace");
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
        float alpha[1] = {0.0F};
        float beta[1] = {0.0F};
        float rwork[8] = {0.0F};
        float _Complex a[1] = {3.0F + (4.0F * (_Complex_I))};
        float _Complex b[1] = {4.0F + (3.0F * (_Complex_I))};
        float _Complex u[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex v[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex q[1] = {0.0F + (0.0F * (_Complex_I))};
        float _Complex work[3] = {0.0F + (0.0F * (_Complex_I)), 0.0F + (0.0F * (_Complex_I)),
                                  0.0F + (0.0F * (_Complex_I))};

        cggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq, work,
                &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "cggsvd_ 1x1 case succeeds");
        ASSERT_EQ_INT(0, k, "cggsvd_ fallback leaves k at zero");
        ASSERT_EQ_INT(1, l, "cggsvd_ fallback sets l to min(n,p)");
        ASSERT_EQ_FLT(alpha[0], 0.70710677F, 1.0e-5F, "cggsvd_ alpha uses complex magnitudes");
        ASSERT_EQ_FLT(beta[0], 0.70710677F, 1.0e-5F, "cggsvd_ beta uses complex magnitudes");
        ASSERT_EQ_FLT(crealf(u[0]), 1.0F, 1.0e-6F, "cggsvd_ fills U with identity");
        ASSERT_EQ_FLT(cimagf(u[0]), 0.0F, 1.0e-6F, "cggsvd_ U identity has zero imaginary part");
        ASSERT_EQ_FLT(crealf(v[0]), 1.0F, 1.0e-6F, "cggsvd_ fills V with identity");
        ASSERT_EQ_FLT(crealf(q[0]), 1.0F, 1.0e-6F, "cggsvd_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_cggsvd_basic();
    print_test_summary("cggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
