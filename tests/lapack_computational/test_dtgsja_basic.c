/* Test for dtgsja_ - GSVD iterative computation for real matrix pair (double)
 * Note: dtgsja_ uses non-standard int* job parameters (not char*) */
#include "../test_common.h"
#include <stdlib.h>

extern void dtgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m, const int *p, const int *n,
                    const int *k, const int *l, double *a, const int *lda, double *b, const int *ldb,
                    const double *tola, const double *tolb, double *alpha, double *beta, double *u, const int *ldu,
                    double *v, const int *ldv, double *q, const int *ldq, double *work, int *ncycle, int *info);

static void test_dtgsja_n_zero(void) {
    TEST_SUITE("dtgsja_ n=0 trivial case");
    TEST_CASE("n=0 -> ncycle=0, info=0");
    {
        const int jobu = 'N';
        const int jobv = 'N';
        const int jobq = 'N';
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
        double a[1] = {0.0};
        double b[1] = {0.0};
        const double tola = 1e-12;
        const double tolb = 1e-12;
        double alpha[1];
        double beta_v[1];
        double u[1];
        double v[1];
        double q[1];
        double work[8];
        int ncycle = -1;
        int info = 0;
        dtgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "dtgsja_: n=0 returns info=0");
        ASSERT_EQ_INT(ncycle, 0, "dtgsja_: n=0 returns ncycle=0");
    }
}

static void test_dtgsja_trivial_diagonal(void) {
    TEST_SUITE("dtgsja_ diagonal GSVD");
    TEST_CASE("GSVD of 1x1 diagonal pair [2] and [3] -> info=0");
    {
        const int jobu = 'N';
        const int jobv = 'N';
        const int jobq = 'N';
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
        double a[1] = {2.0};
        double b[1] = {3.0};
        const double tola = 2e-12;
        const double tolb = 3e-12;
        double alpha[1];
        double beta_v[1];
        double u[1] = {1.0};
        double v[1] = {1.0};
        double q[1] = {1.0};
        double work[8];
        int ncycle = -1;
        int info = 0;
        dtgsja_(&jobu, &jobv, &jobq, &m, &p, &n, &k, &l, a, &lda, b, &ldb, &tola, &tolb, alpha, beta_v, u, &ldu, v,
                &ldv, q, &ldq, work, &ncycle, &info);
        ASSERT_EQ_INT(info, 0, "dtgsja_: 1x1 diagonal GSVD returns info=0");
        ASSERT_TRUE(ncycle >= 0, "dtgsja_: ncycle is non-negative");
        ASSERT_EQ_DBL(alpha[0], 0.5547001962252291, 1.0e-12, "dtgsja_: alpha uses normalized A magnitude");
        ASSERT_EQ_DBL(beta_v[0], 0.8320502943378437, 1.0e-12, "dtgsja_: beta uses normalized B magnitude");
    }
}

int main(void) {
    srand(42);
    test_dtgsja_n_zero();
    test_dtgsja_trivial_diagonal();
    print_test_summary("dtgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
