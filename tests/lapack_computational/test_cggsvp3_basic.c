#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_cggsvp3_basic(void) {
    TEST_SUITE("cggsvp3_ basic");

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
        float _Complex u[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex v[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex q[4] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
                               0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float rwork[2] = {0.0F, 0.0F};
        float _Complex tau[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        cggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, (float _Complex *)a, &lda, (float _Complex *)b, &ldb, &tola,
                 &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq, iwork, rwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cggsvp3_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cggsvp3_ reports a positive workspace requirement");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0e-6F, "cggsvp3_ workspace query stays real");
    }

    TEST_CASE("1x1 preprocessing keeps one active generalized column");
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
        float rwork[2] = {0.0F, 0.0F};
        float tola = 0.1F;
        float tolb = 0.1F;
        float _Complex a[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex b[1] = {4.0F + 3.0F * _Complex_I};
        float _Complex u[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex v[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex q[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[128] = {0};

        cggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, rwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cggsvp3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "cggsvp3_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "cggsvp3_ keeps one active generalized column");
        ASSERT_TRUE(cabsf(u[0]) > 0.0F, "cggsvp3_ generates a nonzero U factor");
        ASSERT_TRUE(cabsf(v[0]) > 0.0F, "cggsvp3_ generates a nonzero V factor");
        ASSERT_EQ_FLT(cabsf(q[0]), 1.0F, 1.0e-6F, "cggsvp3_ initializes Q with unit magnitude");
    }
}

int main(void) {
    srand(42);
    test_cggsvp3_basic();
    print_test_summary("cggsvp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

