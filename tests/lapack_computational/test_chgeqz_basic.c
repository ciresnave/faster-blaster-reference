#include "../test_common.h"

extern void chgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                    float _Complex *t, int *ldt, float _Complex *alpha, float _Complex *beta, float _Complex *q,
                    int *ldq, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chgeqz_basic(void) {
    TEST_SUITE("chgeqz_ basic");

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
        float _Complex h[1] = {make_cf(2.0F, 3.0F)};
        float _Complex t[1] = {make_cf(4.0F, -1.0F)};
        float _Complex alpha[1] = {make_cf(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cf(0.0F, 0.0F)};
        float _Complex q[1] = {make_cf(0.0F, 0.0F)};
        float _Complex z[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-1, info, "chgeqz invalid job");

        job = 'E';
        compq = 'X';
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-2, info, "chgeqz invalid compq");

        compq = 'N';
        compz = 'X';
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-3, info, "chgeqz invalid compz");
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
        float _Complex h[4] = {make_cf(2.0F, 3.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F)};
        float _Complex t[4] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        float _Complex alpha[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex beta[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex q[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float rwork[2] = {0.0F, 0.0F};

        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-4, info, "chgeqz negative n");

        n = 2;
        ilo = 0;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-5, info, "chgeqz invalid ilo");

        ilo = 1;
        ihi = 3;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-6, info, "chgeqz invalid ihi");

        ihi = 2;
        ldh = 1;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-8, info, "chgeqz invalid ldh");

        ldh = 2;
        ldt = 1;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-10, info, "chgeqz invalid ldt");

        ldt = 2;
        compq = 'I';
        ldq = 1;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-14, info, "chgeqz invalid ldq");

        compq = 'N';
        compz = 'I';
        ldq = 2;
        ldz = 1;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-16, info, "chgeqz invalid ldz");

        compz = 'N';
        ldz = 2;
        lwork = 1;
        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(-18, info, "chgeqz invalid lwork");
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
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, NULL, &ldh, NULL, &ldt, NULL, NULL, NULL, &ldq, NULL, &ldz, work,
                &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "chgeqz n=0 info");
        ASSERT_EQ_FLT(__real__ work[0], 1.0F, 1.0E-6F, "chgeqz n=0 workspace real");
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
        float _Complex h[1] = {make_cf(2.0F, 3.0F)};
        float _Complex t[1] = {make_cf(4.0F, -1.0F)};
        float _Complex alpha[1] = {make_cf(0.0F, 0.0F)};
        float _Complex beta[1] = {make_cf(0.0F, 0.0F)};
        float _Complex q[1] = {make_cf(0.0F, 0.0F)};
        float _Complex z[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(0, info, "chgeqz 1x1 info");
        ASSERT_EQ_FLT(__real__ alpha[0], 2.0F, 1.0E-6F, "chgeqz 1x1 alpha real");
        ASSERT_EQ_FLT(__imag__ alpha[0], 3.0F, 1.0E-6F, "chgeqz 1x1 alpha imag");
        ASSERT_EQ_FLT(__real__ beta[0], 4.0F, 1.0E-6F, "chgeqz 1x1 beta real");
        ASSERT_EQ_FLT(__imag__ beta[0], -1.0F, 1.0E-6F, "chgeqz 1x1 beta imag");
        ASSERT_EQ_FLT(__real__ q[0], 1.0F, 1.0E-6F, "chgeqz 1x1 q real");
        ASSERT_EQ_FLT(__imag__ q[0], 0.0F, 1.0E-6F, "chgeqz 1x1 q imag");
        ASSERT_EQ_FLT(__real__ z[0], 1.0F, 1.0E-6F, "chgeqz 1x1 z real");
        ASSERT_EQ_FLT(__imag__ z[0], 0.0F, 1.0E-6F, "chgeqz 1x1 z imag");
        ASSERT_EQ_FLT(__real__ work[0], 1.0F, 1.0E-6F, "chgeqz 1x1 workspace real");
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
        float _Complex h[4] = {make_cf(1.0F, 2.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, -1.0F)};
        float _Complex t[4] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 2.0F)};
        float _Complex alpha[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex beta[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex q[4] = {make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[4] = {make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F), make_cf(5.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float rwork[2] = {0.0F, 0.0F};

        chgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alpha, beta, q, &ldq, z, &ldz, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(0, info, "chgeqz 2x2 info");
        ASSERT_EQ_FLT(__real__ alpha[0], 1.0F, 1.0E-6F, "chgeqz alpha0 real");
        ASSERT_EQ_FLT(__imag__ alpha[0], 2.0F, 1.0E-6F, "chgeqz alpha0 imag");
        ASSERT_EQ_FLT(__real__ alpha[1], 3.0F, 1.0E-6F, "chgeqz alpha1 real");
        ASSERT_EQ_FLT(__imag__ alpha[1], -1.0F, 1.0E-6F, "chgeqz alpha1 imag");
        ASSERT_EQ_FLT(__real__ beta[0], 4.0F, 1.0E-6F, "chgeqz beta0 real");
        ASSERT_EQ_FLT(__imag__ beta[0], 0.0F, 1.0E-6F, "chgeqz beta0 imag");
        ASSERT_EQ_FLT(__real__ beta[1], 5.0F, 1.0E-6F, "chgeqz beta1 real");
        ASSERT_EQ_FLT(__imag__ beta[1], 2.0F, 1.0E-6F, "chgeqz beta1 imag");
        ASSERT_EQ_FLT(__real__ q[0], 1.0F, 1.0E-6F, "chgeqz q00 real");
        ASSERT_EQ_FLT(__real__ q[3], 1.0F, 1.0E-6F, "chgeqz q11 real");
        ASSERT_EQ_FLT(__real__ z[0], 1.0F, 1.0E-6F, "chgeqz z00 real");
        ASSERT_EQ_FLT(__real__ z[3], 1.0F, 1.0E-6F, "chgeqz z11 real");
        ASSERT_EQ_FLT(__real__ work[0], 2.0F, 1.0E-6F, "chgeqz workspace real");
    }
}

int main(void) {
    srand(42);
    test_chgeqz_basic();
    print_test_summary("chgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
