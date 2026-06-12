#include "../test_common.h"
#include <stdlib.h>

extern void sggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float *a, int *lda, float *b,
                     int *ldb, float *tola, float *tolb, int *k, int *l, float *u, int *ldu, float *v, int *ldv,
                     float *q, int *ldq, int *iwork, float *tau, float *work, int *lwork, int *info);

static void test_sggsvp3_basic(void) {
    TEST_SUITE("sggsvp3_ basic");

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
        float tola = 0.0F;
        float tolb = 0.0F;
        float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float b[2] = {1.0F, 0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[1] = {0.0F};

        sggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvp3_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sggsvp3_ reports a positive workspace requirement");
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
        float tola = 0.1F;
        float tolb = 0.1F;
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[128] = {0.0F};

        sggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggsvp3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "sggsvp3_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "sggsvp3_ detects one significant B column");
        ASSERT_EQ_FLT(u[0], 1.0F, 1.0e-6F, "sggsvp3_ fills U with identity");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0e-6F, "sggsvp3_ fills V with identity");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "sggsvp3_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_sggsvp3_basic();
    print_test_summary("sggsvp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}