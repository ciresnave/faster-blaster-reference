#include "../test_common.h"
#include <stdlib.h>

extern void dggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double *a, int *lda, double *b,
                     int *ldb, double *tola, double *tolb, int *k, int *l, double *u, int *ldu, double *v, int *ldv,
                     double *q, int *ldq, int *iwork, double *tau, double *work, int *lwork, int *info);

static void test_dggsvp3_basic(void) {
    TEST_SUITE("dggsvp3_ basic");

    TEST_CASE("Workspace query returns positive size");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        int m = 2;
        int p = 1;
        int n = 2;
        int lda = 2;
        int ldb = 1;
        int k = -1;
        int l = -1;
        int ldu = 1;
        int ldv = 1;
        int ldq = 2;
        int lwork = -1;
        int info = -1;
        int iwork[2] = {0, 0};
        double tola = 0.0;
        double tolb = 0.0;
        double a[4] = {1.0, 0.0, 0.0, 1.0};
        double b[2] = {1.0, 0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvp3_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggsvp3_ reports a positive workspace requirement");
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
        int lwork = 128;
        int info = -1;
        int iwork[1] = {0};
        double tola = 0.1;
        double tolb = 0.1;
        double a[1] = {3.0};
        double b[1] = {4.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double q[1] = {0.0};
        double tau[1] = {0.0};
        double work[128] = {0.0};

        dggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dggsvp3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "dggsvp3_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "dggsvp3_ detects one significant B column");
        ASSERT_EQ_DBL(u[0], 1.0, 1.0e-12, "dggsvp3_ fills U with identity");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0e-12, "dggsvp3_ fills V with identity");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dggsvp3_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_dggsvp3_basic();
    print_test_summary("dggsvp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}