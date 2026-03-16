/* Test for ctgsja_ - GSVD iterative computation for complex matrix pair (single complex)
 * Uses CORRECT char* job parameters (not wrong geev-style impl).
 * Tests will fail until ctgsja_ is correctly implemented. */
#include "../test_common.h"
#include <stdlib.h>

/* CORRECT LAPACK ctgsja_ signature */
extern void ctgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                    const int *k, const int *l, float _Complex *a, const int *lda, float _Complex *b, const int *ldb,
                    const float *tola, const float *tolb, float *alpha, float *beta, float _Complex *u, const int *ldu,
                    float _Complex *v, const int *ldv, float _Complex *q, const int *ldq, float _Complex *work,
                    int *ncycle, int *info);

static void test_ctgsja_n_zero(void) {
    TEST_SUITE("ctgsja_ n=0 trivial case");
    TEST_CASE("n=0 -> ncycle=0, info=0");
    {
        const char jobu = 'N';
        const char jobv = 'N';
        const char jobq = 'N';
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
        float _Complex a[1] = {0.0f};
        float _Complex b[1] = {0.0f};
        const float tola = 1e-6f;
        const float tolb = 1e-6f;
        float alpha[1];
        float beta_v[1];
        float _Complex u[1];
        float _Complex v[1];
        float _Complex q[1];
        float _Complex work[8];
        int ncycle = -1;
        int info = 0;
        ctgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "ctgsja_: n=0 returns info=0");
        ASSERT_EQ_INT(ncycle, 0, "ctgsja_: n=0 returns ncycle=0");
    }
}

static void test_ctgsja_trivial_diagonal(void) {
    TEST_SUITE("ctgsja_ diagonal GSVD");
    TEST_CASE("GSVD of 1x1 complex diagonal pair [2+0i] and [3+0i] -> info=0");
    {
        const char jobu = 'N';
        const char jobv = 'N';
        const char jobq = 'N';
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
        float _Complex a[1] = {2.0f};
        float _Complex b[1] = {3.0f};
        const float tola = 2e-6f;
        const float tolb = 3e-6f;
        float alpha[1];
        float beta_v[1];
        float _Complex u[1] = {1.0f};
        float _Complex v[1] = {1.0f};
        float _Complex q[1] = {1.0f};
        float _Complex work[8];
        int ncycle = -1;
        int info = 0;
        ctgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "ctgsja_: 1x1 diagonal GSVD returns info=0");
        ASSERT_TRUE(ncycle >= 0, "ctgsja_: ncycle is non-negative");
    }
}

int main(void) {
    srand(42);
    test_ctgsja_n_zero();
    test_ctgsja_trivial_diagonal();
    print_test_summary("ctgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
