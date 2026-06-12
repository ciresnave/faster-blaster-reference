#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_zggsvp3_basic(void) {
    TEST_SUITE("zggsvp3_ basic");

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
        double _Complex u[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex v[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex q[4] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double rwork[2] = {0.0, 0.0};
        double _Complex tau[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, (double _Complex *)a, &lda, (double _Complex *)b, &ldb, &tola,
                 &tolb, &k, &l, u, &ldu, v, &ldv, q, &ldq, iwork, rwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zggsvp3_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zggsvp3_ reports a positive workspace requirement");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0e-12, "zggsvp3_ workspace query stays real");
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
        double rwork[2] = {0.0, 0.0};
        double tola = 0.1;
        double tolb = 0.1;
        double _Complex a[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex b[1] = {4.0 + 3.0 * _Complex_I};
        double _Complex u[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex v[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex q[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[128] = {0};

        zggsvp3_(&jobu, &jobv, &jobq, &m, &p, &n, a, &lda, b, &ldb, &tola, &tolb, &k, &l, u, &ldu, v, &ldv, q,
                 &ldq, iwork, rwork, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zggsvp3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "zggsvp3_ keeps k at zero in fallback mode");
        ASSERT_EQ_INT(l, 1, "zggsvp3_ keeps one active generalized column");
        ASSERT_TRUE(cabs(u[0]) > 0.0, "zggsvp3_ generates a nonzero U factor");
        ASSERT_TRUE(cabs(v[0]) > 0.0, "zggsvp3_ generates a nonzero V factor");
        ASSERT_EQ_DBL(cabs(q[0]), 1.0, 1.0e-12, "zggsvp3_ initializes Q with unit magnitude");
    }
}

int main(void) {
    srand(42);
    test_zggsvp3_basic();
    print_test_summary("zggsvp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

