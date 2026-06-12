/* Deterministic tests for sggsvp_. */
#include "../test_common.h"
#include <stdlib.h>

extern void sggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n, float *a, const int *lda, float *b, const int *ldb, const float *tola, const float *tolb, int *k, int *l, float *u, const int *ldu, float *v, const int *ldv, float *q, const int *ldq, int *iwork, float *tau, float *work, int *info);

static void test_sggsvp_basic(void) {
    TEST_SUITE("sggsvp_ basic");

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
        float tola = 0.0F;
        float tolb = 0.0F;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sggsvp_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq,
                &iwork, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sggsvp_ accepts n=0");
        ASSERT_EQ_INT(k, 0, "sggsvp_ keeps k at zero for empty input");
        ASSERT_EQ_INT(l, 0, "sggsvp_ keeps l at zero for empty input");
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
        float tola = 0.1F;
        float tolb = 0.1F;
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float q[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[64] = {0.0F};

        sggsvp_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq,
                &iwork, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sggsvp_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "sggsvp_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "sggsvp_ detects one significant B column");
        ASSERT_EQ_FLT(u[0], 1.0F, 1.0e-6F, "sggsvp_ fills U with identity");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0e-6F, "sggsvp_ fills V with identity");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "sggsvp_ fills Q with identity");
    }
}

int main(void) {
    srand(42);
    test_sggsvp_basic();
    print_test_summary("sggsvp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
