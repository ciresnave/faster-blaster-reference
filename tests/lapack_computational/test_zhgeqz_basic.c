#include "../test_common.h"

extern void zhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                    double _Complex *t, int *ldt, double _Complex *alpha, double _Complex *beta, double _Complex *q,
                    int *ldq, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhgeqz_basic(void) {
    TEST_SUITE("zhgeqz_ basic");

    TEST_CASE("Invalid job and companion flags return argument errors");
    {
        char job = 'X';
        char compq = 'N';
        char compz = 'N';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldt = 1;
        int ldq = 1;
        int ldz = 1;
        int lwork = 1;
        int info = 0;
        double _Complex h[1] = {make_cd(2.0, 3.0)};
        double _Complex t[1] = {make_cd(4.0, -1.0)};
        double _Complex alpha[1] = {make_cd(0.0, 0.0)};
        double _Complex beta[1] = {make_cd(0.0, 0.0)};
        double _Complex q[1] = {make_cd(0.0, 0.0)};
        double _Complex z[1] = {make_cd(0.0, 0.0)};
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-1, info, "zhgeqz invalid job");

        job = 'E';
        compq = 'X';
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-2, info, "zhgeqz invalid compq");

        compq = 'N';
        compz = 'X';
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-3, info, "zhgeqz invalid compz");
    }

    TEST_CASE("Negative n and invalid dimensions are rejected");
    {
        char job = 'E';
        char compq = 'N';
        char compz = 'N';
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 2;
        int ldt = 2;
        int ldq = 2;
        int ldz = 2;
        int lwork = 2;
        int info = 0;
        double _Complex h[4] = {make_cd(2.0, 3.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0)};
        double _Complex t[4] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        double _Complex alpha[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex beta[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex q[4] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex z[4] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double rwork[2] = {0.0, 0.0};

        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-4, info, "zhgeqz negative n");

        n = 2;
        ilo = 0;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-5, info, "zhgeqz invalid ilo");

        ilo = 1;
        ihi = 3;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-6, info, "zhgeqz invalid ihi");

        ihi = 2;
        ldh = 1;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-8, info, "zhgeqz invalid ldh");

        ldh = 2;
        ldt = 1;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-10, info, "zhgeqz invalid ldt");

        ldt = 2;
        compq = 'I';
        ldq = 1;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-14, info, "zhgeqz invalid ldq");

        compq = 'N';
        compz = 'I';
        ldq = 2;
        ldz = 1;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-16, info, "zhgeqz invalid ldz");

        compz = 'N';
        ldz = 2;
        lwork = 1;
        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-18, info, "zhgeqz invalid lwork");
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
        int info = -1;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, NULL, &ldh, NULL, &ldt, NULL, NULL, NULL, &ldq, NULL, &ldz, work,
                &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhgeqz n=0 info");
        ASSERT_EQ_DBL(__real__ work[0], 1.0, 1.0E-12, "zhgeqz n=0 workspace real");
    }

    TEST_CASE("One-by-one problem returns alpha beta and identity transforms");
    {
        char job = 'S';
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldt = 1;
        int ldq = 1;
        int ldz = 1;
        int lwork = 1;
        int info = -1;
        double _Complex h[1] = {make_cd(2.0, 3.0)};
        double _Complex t[1] = {make_cd(4.0, -1.0)};
        double _Complex alpha[1] = {make_cd(0.0, 0.0)};
        double _Complex beta[1] = {make_cd(0.0, 0.0)};
        double _Complex q[1] = {make_cd(0.0, 0.0)};
        double _Complex z[1] = {make_cd(0.0, 0.0)};
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(0, info, "zhgeqz 1x1 info");
        ASSERT_EQ_DBL(__real__ alpha[0], 2.0, 1.0E-12, "zhgeqz 1x1 alpha real");
        ASSERT_EQ_DBL(__imag__ alpha[0], 3.0, 1.0E-12, "zhgeqz 1x1 alpha imag");
        ASSERT_EQ_DBL(__real__ beta[0], 4.0, 1.0E-12, "zhgeqz 1x1 beta real");
        ASSERT_EQ_DBL(__imag__ beta[0], -1.0, 1.0E-12, "zhgeqz 1x1 beta imag");
        ASSERT_EQ_DBL(__real__ q[0], 1.0, 1.0E-12, "zhgeqz 1x1 q real");
        ASSERT_EQ_DBL(__imag__ q[0], 0.0, 1.0E-12, "zhgeqz 1x1 q imag");
        ASSERT_EQ_DBL(__real__ z[0], 1.0, 1.0E-12, "zhgeqz 1x1 z real");
        ASSERT_EQ_DBL(__imag__ z[0], 0.0, 1.0E-12, "zhgeqz 1x1 z imag");
        ASSERT_EQ_DBL(__real__ work[0], 1.0, 1.0E-12, "zhgeqz 1x1 workspace real");
    }

    TEST_CASE("Diagonal two-by-two problem returns diagonal generalized eigenvalue data");
    {
        char job = 'E';
        char compq = 'I';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldt = 2;
        int ldq = 2;
        int ldz = 2;
        int lwork = 2;
        int info = -1;
        double _Complex h[4] = {make_cd(1.0, 2.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, -1.0)};
        double _Complex t[4] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 2.0)};
        double _Complex alpha[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex beta[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex q[4] = {make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(3.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex z[4] = {make_cd(0.0, 0.0), make_cd(4.0, 0.0), make_cd(5.0, 0.0), make_cd(0.0, 0.0)};
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double rwork[2] = {0.0, 0.0};

        zhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(0, info, "zhgeqz 2x2 info");
        ASSERT_EQ_DBL(__real__ alpha[0], 1.0, 1.0E-12, "zhgeqz alpha0 real");
        ASSERT_EQ_DBL(__imag__ alpha[0], 2.0, 1.0E-12, "zhgeqz alpha0 imag");
        ASSERT_EQ_DBL(__real__ alpha[1], 3.0, 1.0E-12, "zhgeqz alpha1 real");
        ASSERT_EQ_DBL(__imag__ alpha[1], -1.0, 1.0E-12, "zhgeqz alpha1 imag");
        ASSERT_EQ_DBL(__real__ beta[0], 4.0, 1.0E-12, "zhgeqz beta0 real");
        ASSERT_EQ_DBL(__imag__ beta[0], 0.0, 1.0E-12, "zhgeqz beta0 imag");
        ASSERT_EQ_DBL(__real__ beta[1], 5.0, 1.0E-12, "zhgeqz beta1 real");
        ASSERT_EQ_DBL(__imag__ beta[1], 2.0, 1.0E-12, "zhgeqz beta1 imag");
        ASSERT_EQ_DBL(__real__ q[0], 1.0, 1.0E-12, "zhgeqz q00 real");
        ASSERT_EQ_DBL(__real__ q[3], 1.0, 1.0E-12, "zhgeqz q11 real");
        ASSERT_EQ_DBL(__real__ z[0], 1.0, 1.0E-12, "zhgeqz z00 real");
        ASSERT_EQ_DBL(__real__ z[3], 1.0, 1.0E-12, "zhgeqz z11 real");
        ASSERT_EQ_DBL(__real__ work[0], 2.0, 1.0E-12, "zhgeqz workspace real");
    }
}

int main(void) {
    srand(42);
    test_zhgeqz_basic();
    print_test_summary("zhgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
