/* Test for ztgsja_ - GSVD iterative computation for complex matrix pair (double complex)
 * Uses CORRECT char* job parameters.
 * Tests will fail until ztgsja_ is correctly implemented. */
#include "../test_common.h"
#include <stdlib.h>

/* CORRECT LAPACK ztgsja_ signature */
extern void ztgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                    const int *k, const int *l, double _Complex *a, const int *lda, double _Complex *b, const int *ldb,
                    const double *tola, const double *tolb, double *alpha, double *beta, double _Complex *u,
                    const int *ldu, double _Complex *v, const int *ldv, double _Complex *q, const int *ldq,
                    double _Complex *work, int *ncycle, int *info);

static void test_ztgsja_n_zero(void) {
    TEST_SUITE("ztgsja_ n=0 trivial case");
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
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        const double tola = 1e-12;
        const double tolb = 1e-12;
        double alpha[1];
        double beta_v[1];
        double _Complex u[1];
        double _Complex v[1];
        double _Complex q[1];
        double _Complex work[8];
        int ncycle = -1;
        int info = 0;
        ztgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "ztgsja_: n=0 returns info=0");
        ASSERT_EQ_INT(ncycle, 0, "ztgsja_: n=0 returns ncycle=0");
    }
}

static void test_ztgsja_trivial_diagonal(void) {
    TEST_SUITE("ztgsja_ diagonal GSVD");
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
        double _Complex a[1] = {2.0};
        double _Complex b[1] = {3.0};
        const double tola = 2e-12;
        const double tolb = 3e-12;
        double alpha[1];
        double beta_v[1];
        double _Complex u[1] = {1.0};
        double _Complex v[1] = {1.0};
        double _Complex q[1] = {1.0};
        double _Complex work[8];
        int ncycle = -1;
        int info = 0;
        ztgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "ztgsja_: 1x1 diagonal GSVD returns info=0");
        ASSERT_TRUE(ncycle >= 0, "ztgsja_: ncycle is non-negative");
    }
}

int main(void) {
    srand(42);
    test_ztgsja_n_zero();
    test_ztgsja_trivial_diagonal();
    print_test_summary("ztgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
