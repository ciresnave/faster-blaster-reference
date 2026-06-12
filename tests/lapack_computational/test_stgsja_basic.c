/* Test for stgsja_ - GSVD iterative computation for real matrix pair (single)
 * Note: stgsja_ uses non-standard int* job parameters (not char*) */
#include "../test_common.h"
#include <stdlib.h>

extern void stgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m, const int *p, const int *n,
                    const int *k, const int *l, float *a, const int *lda, float *b, const int *ldb, const float *tola,
                    const float *tolb, float *alpha, float *beta, float *u, const int *ldu, float *v, const int *ldv,
                    float *q, const int *ldq, float *work, int *ncycle, int *info);

static void test_stgsja_n_zero(void) {
    TEST_SUITE("stgsja_ n=0 trivial case");
    TEST_CASE("n=0 -> ncycle=0, info=0");
    {
        /* jobu/jobv/jobq: integer code for 'N' (no accumulation) = 78 */
        const int jobu = (int)'N';
        const int jobv = (int)'N';
        const int jobq = (int)'N';
        const int m = 0;
        const int p = 0;
        const int n = 0;
        const int k = 0;
        const int l = 0;
        const int lda = 1;
        const int ldb = 1;
        const int ldu = 1;
        const int ldv = 1;
        const int ldq = 1;
        float a[1] = {0.0f};
        float b[1] = {0.0f};
        const float tola = 1e-6f;
        const float tolb = 1e-6f;
        float alpha[1];
        float beta_v[1];
        float u[1];
        float v[1];
        float q[1];
        float work[8];
        int ncycle = -1;
        int info = 0;
        stgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "stgsja_: n=0 returns info=0");
        ASSERT_EQ_INT(ncycle, 0, "stgsja_: n=0 returns ncycle=0");
    }
}

static void test_stgsja_trivial_diagonal(void) {
    TEST_SUITE("stgsja_ diagonal GSVD");
    TEST_CASE("GSVD of 1x1 diagonal pair [2] and [3] -> alpha/beta=2/3");
    {
        /* For 1x1: A=[2], B=[3], k=0, l=1
         * Expected: alpha=[1.0], beta=[0.0] if A dominates, or alpha/beta=A/sqrt(A^2+B^2)
         * More precisely for GSVD: sigma1=2/sqrt(4+9), sigma2=3/sqrt(4+9) with R=sqrt(13)
         * The result should satisfy info=0 */
        const int jobu = (int)'N';
        const int jobv = (int)'N';
        const int jobq = (int)'N';
        const int m = 1;
        const int p = 1;
        const int n = 1;
        const int k = 0;
        const int l = 1;
        const int lda = 1;
        const int ldb = 1;
        const int ldu = 1;
        const int ldv = 1;
        const int ldq = 1;
        float a[1] = {2.0f};
        float b[1] = {3.0f};
        const float tola = 2e-6f;
        const float tolb = 3e-6f;
        float alpha[1];
        float beta_v[1];
        float u[1] = {1.0f};
        float v[1] = {1.0f};
        float q[1] = {1.0f};
        float work[8];
        int ncycle = -1;
        int info = 0;
        stgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "stgsja_: 1x1 diagonal GSVD returns info=0");
        ASSERT_TRUE(ncycle >= 0, "stgsja_: ncycle is non-negative");
        ASSERT_EQ_FLT(alpha[0], 0.5547002F, 1.0e-6F, "stgsja_: alpha uses normalized A magnitude");
        ASSERT_EQ_FLT(beta_v[0], 0.8320503F, 1.0e-6F, "stgsja_: beta uses normalized B magnitude");
    }
}

int main(void) {
    srand(42);
    test_stgsja_n_zero();
    test_stgsja_trivial_diagonal();
    print_test_summary("stgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
