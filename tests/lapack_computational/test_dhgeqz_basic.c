#include "../test_common.h"

extern void dhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *t, int *ldt, double *alphar, double *alphai, double *beta, double *q, int *ldq, double *z, int *ldz, double *work, int *lwork, int *info);

static void test_dhgeqz_basic(void) {
    TEST_SUITE("dhgeqz_ basic");

    TEST_CASE("Invalid job and companion flags return argument errors");
    {
        char job = 'X';
        char compq = 'N';
        char compz = 'N';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        double h[1] = {2.0};
        int ldh = 1;
        double t[1] = {4.0};
        int ldt = 1;
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double q[1] = {0.0};
        int ldq = 1;
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;

        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dhgeqz invalid job");

        job = 'E';
        compq = 'X';
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dhgeqz invalid compq");

        compq = 'N';
        compz = 'X';
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-3, info, "dhgeqz invalid compz");
    }

    TEST_CASE("Negative n and invalid dimensions are rejected");
    {
        char job = 'E';
        char compq = 'N';
        char compz = 'N';
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        double h[4] = {2.0, 0.0, 0.0, 6.0};
        int ldh = 2;
        double t[4] = {4.0, 0.0, 0.0, 3.0};
        int ldt = 2;
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {0.0, 0.0};
        double beta[2] = {0.0, 0.0};
        double q[4] = {0.0};
        int ldq = 2;
        double z[4] = {0.0};
        int ldz = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = 0;

        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dhgeqz negative n");

        n = 2;
        ilo = 0;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-5, info, "dhgeqz invalid ilo");

        ilo = 1;
        ihi = 3;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-6, info, "dhgeqz invalid ihi");

        ihi = 2;
        ldh = 1;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-8, info, "dhgeqz invalid ldh");

        ldh = 2;
        ldt = 1;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-10, info, "dhgeqz invalid ldt");

        ldt = 2;
        compq = 'I';
        ldq = 1;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-15, info, "dhgeqz invalid ldq");

        compq = 'N';
        compz = 'I';
        ldq = 2;
        ldz = 1;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-17, info, "dhgeqz invalid ldz");

        compz = 'N';
        ldz = 2;
        lwork = 1;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-19, info, "dhgeqz invalid lwork");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char job = 'E';
        char compq = 'N';
        char compz = 'N';
        int n = 0;
        int ilo = 0;
        int ihi = 0;
        int ldh = 1;
        int ldt = 1;
        int ldq = 1;
        int ldz = 1;
        int lwork = 1;
        double work[1] = {0.0};
        int info = -1;

        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, NULL, &ldh, NULL, &ldt, NULL, NULL, NULL, NULL, &ldq, NULL, &ldz,
                work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dhgeqz n=0 info");
        ASSERT_EQ_DBL(work[0], 1.0, 1.0E-12, "dhgeqz n=0 workspace");
    }

    TEST_CASE("One-by-one diagonal problem returns alpha beta and identity transforms");
    {
        char job = 'S';
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        double h[1] = {2.0};
        int ldh = 1;
        double t[1] = {4.0};
        int ldt = 1;
        double alphar[1] = {0.0};
        double alphai[1] = {1.0};
        double beta[1] = {0.0};
        double q[1] = {0.0};
        int ldq = 1;
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int info = -1;

        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(0, info, "dhgeqz 1x1 info");
        ASSERT_EQ_DBL(alphar[0], 2.0, 1.0E-12, "dhgeqz 1x1 alphar");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dhgeqz 1x1 alphai");
        ASSERT_EQ_DBL(beta[0], 4.0, 1.0E-12, "dhgeqz 1x1 beta");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0E-12, "dhgeqz 1x1 q");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0E-12, "dhgeqz 1x1 z");
        ASSERT_EQ_DBL(work[0], 1.0, 1.0E-12, "dhgeqz 1x1 workspace");
    }

    TEST_CASE("Diagonal two-by-two problem returns diagonal generalized eigenvalue data");
    {
        char job = 'E';
        char compq = 'I';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        double h[4] = {2.0, 0.0, 0.0, 6.0};
        int ldh = 2;
        double t[4] = {4.0, 0.0, 0.0, 3.0};
        int ldt = 2;
        double alphar[2] = {0.0, 0.0};
        double alphai[2] = {1.0, 1.0};
        double beta[2] = {0.0, 0.0};
        double q[4] = {0.0, 2.0, 3.0, 0.0};
        int ldq = 2;
        double z[4] = {0.0, 4.0, 5.0, 0.0};
        int ldz = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(0, info, "dhgeqz 2x2 info");
        ASSERT_EQ_DBL(alphar[0], 2.0, 1.0E-12, "dhgeqz alphar0");
        ASSERT_EQ_DBL(alphar[1], 6.0, 1.0E-12, "dhgeqz alphar1");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dhgeqz alphai0");
        ASSERT_EQ_DBL(alphai[1], 0.0, 1.0E-12, "dhgeqz alphai1");
        ASSERT_EQ_DBL(beta[0], 4.0, 1.0E-12, "dhgeqz beta0");
        ASSERT_EQ_DBL(beta[1], 3.0, 1.0E-12, "dhgeqz beta1");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0E-12, "dhgeqz q00");
        ASSERT_EQ_DBL(q[3], 1.0, 1.0E-12, "dhgeqz q11");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0E-12, "dhgeqz z00");
        ASSERT_EQ_DBL(z[3], 1.0, 1.0E-12, "dhgeqz z11");
        ASSERT_EQ_DBL(work[0], 2.0, 1.0E-12, "dhgeqz workspace");
    }
}

int main(void) {
    srand(42);
    test_dhgeqz_basic();
    print_test_summary("dhgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
