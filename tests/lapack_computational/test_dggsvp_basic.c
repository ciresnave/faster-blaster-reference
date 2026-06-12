/* Deterministic tests for dggsvp_. */
#include "../test_common.h"
#include <stdlib.h>

extern void dggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n, double *a, const int *lda, double *b, const int *ldb, const double *tola, const double *tolb, int *k, int *l, double *u, const int *ldu, double *v, const int *ldv, double *q, const int *ldq, int *iwork, double *tau, double *work, int *info);

static void test_dggsvp_basic(void) {
    TEST_SUITE("dggsvp_ basic");

    TEST_CASE("n=0 returns trivial split");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        int m = 0;
        int p = 0;
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int k = -1;
        int l = -1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 1;
        int info = -1;
        int iwork = 0;
        double tola = 0.0;
        double tolb = 0.0;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dggsvp_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq,
                &iwork, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dggsvp_ accepts n=0");
        ASSERT_EQ_INT(k, 0, "dggsvp_ keeps k at zero for empty input");
        ASSERT_EQ_INT(l, 0, "dggsvp_ keeps l at zero for empty input");
    }

    TEST_CASE("1x1 preprocessing preserves fallback identities");
    {
        char jobu = 'U';
        char jobv = 'V';
        char jobq = 'Q';
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int k = -1;
        int l = -1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 1;
        int info = -1;
        int iwork = 0;
        double tola = 0.1;
        double tolb = 0.1;
        double a[1] = {3.0};
        double b[1] = {4.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double tau[1] = {0.0};
        double work[64] = {0.0};

        dggsvp_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq,
                &iwork, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dggsvp_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "dggsvp_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "dggsvp_ detects one significant B column");
        ASSERT_EQ_DBL(u[0], 1.0, 1.0e-12, "dggsvp_ fills U with identity");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0e-12, "dggsvp_ fills V with identity");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dggsvp_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_dggsvp_basic();
    print_test_summary("dggsvp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
