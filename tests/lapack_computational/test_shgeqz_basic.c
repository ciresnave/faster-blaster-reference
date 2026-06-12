#include "../test_common.h"

extern void shgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *t, int *ldt, float *alphar, float *alphai, float *beta, float *q, int *ldq, float *z, int *ldz, float *work, int *lwork, int *info);

static void test_shgeqz_basic(void) {
    TEST_SUITE("shgeqz_ basic");

    TEST_CASE("Invalid job and companion flags return argument errors");
    {
        char job = 'X';
        char compq = 'N';
        char compz = 'N';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        float h[1] = {2.0f};
        int ldh = 1;
        float t[1] = {4.0f};
        int ldt = 1;
        float alphar[1] = {0.0f};
        float alphai[1] = {0.0f};
        float beta[1] = {0.0f};
        float q[1] = {0.0f};
        int ldq = 1;
        float z[1] = {0.0f};
        int ldz = 1;
        float work[1] = {0.0f};
        int lwork = 1;
        int info = 0;

        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-1, info, "shgeqz invalid job");

        job = 'E';
        compq = 'X';
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-2, info, "shgeqz invalid compq");

        compq = 'N';
        compz = 'X';
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-3, info, "shgeqz invalid compz");
    }

    TEST_CASE("Negative n and invalid dimensions are rejected");
    {
        char job = 'E';
        char compq = 'N';
        char compz = 'N';
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        float h[4] = {2.0f, 0.0f, 0.0f, 6.0f};
        int ldh = 2;
        float t[4] = {4.0f, 0.0f, 0.0f, 3.0f};
        int ldt = 2;
        float alphar[2] = {0.0f, 0.0f};
        float alphai[2] = {0.0f, 0.0f};
        float beta[2] = {0.0f, 0.0f};
        float q[4] = {0.0f};
        int ldq = 2;
        float z[4] = {0.0f};
        int ldz = 2;
        float work[2] = {0.0f, 0.0f};
        int lwork = 2;
        int info = 0;

        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-4, info, "shgeqz negative n");

        n = 2;
        ilo = 0;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-5, info, "shgeqz invalid ilo");

        ilo = 1;
        ihi = 3;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-6, info, "shgeqz invalid ihi");

        ihi = 2;
        ldh = 1;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-8, info, "shgeqz invalid ldh");

        ldh = 2;
        ldt = 1;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-10, info, "shgeqz invalid ldt");

        ldt = 2;
        compq = 'I';
        ldq = 1;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-15, info, "shgeqz invalid ldq");

        compq = 'N';
        compz = 'I';
        ldq = 2;
        ldz = 1;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-17, info, "shgeqz invalid ldz");

        compz = 'N';
        ldz = 2;
        lwork = 1;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(-19, info, "shgeqz invalid lwork");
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
        float work[1] = {0.0f};
        int info = -1;

        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, NULL, &ldh, NULL, &ldt, NULL, NULL, NULL, NULL, &ldq, NULL, &ldz,
                work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "shgeqz n=0 info");
        ASSERT_EQ_FLT(work[0], 1.0f, 1.0E-6f, "shgeqz n=0 workspace");
    }

    TEST_CASE("One-by-one diagonal problem returns alpha beta and identity transforms");
    {
        char job = 'S';
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        float h[1] = {2.0f};
        int ldh = 1;
        float t[1] = {4.0f};
        int ldt = 1;
        float alphar[1] = {0.0f};
        float alphai[1] = {1.0f};
        float beta[1] = {0.0f};
        float q[1] = {0.0f};
        int ldq = 1;
        float z[1] = {0.0f};
        int ldz = 1;
        float work[1] = {0.0f};
        int lwork = 1;
        int info = -1;

        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(0, info, "shgeqz 1x1 info");
        ASSERT_EQ_FLT(alphar[0], 2.0f, 1.0E-6f, "shgeqz 1x1 alphar");
        ASSERT_EQ_FLT(alphai[0], 0.0f, 1.0E-6f, "shgeqz 1x1 alphai");
        ASSERT_EQ_FLT(beta[0], 4.0f, 1.0E-6f, "shgeqz 1x1 beta");
        ASSERT_EQ_FLT(q[0], 1.0f, 1.0E-6f, "shgeqz 1x1 q");
        ASSERT_EQ_FLT(z[0], 1.0f, 1.0E-6f, "shgeqz 1x1 z");
        ASSERT_EQ_FLT(work[0], 1.0f, 1.0E-6f, "shgeqz 1x1 workspace");
    }

    TEST_CASE("Diagonal two-by-two problem returns diagonal generalized eigenvalue data");
    {
        char job = 'E';
        char compq = 'I';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        float h[4] = {2.0f, 0.0f, 0.0f, 6.0f};
        int ldh = 2;
        float t[4] = {4.0f, 0.0f, 0.0f, 3.0f};
        int ldt = 2;
        float alphar[2] = {0.0f, 0.0f};
        float alphai[2] = {1.0f, 1.0f};
        float beta[2] = {0.0f, 0.0f};
        float q[4] = {0.0f, 2.0f, 3.0f, 0.0f};
        int ldq = 2;
        float z[4] = {0.0f, 4.0f, 5.0f, 0.0f};
        int ldz = 2;
        float work[2] = {0.0f, 0.0f};
        int lwork = 2;
        int info = -1;

        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work,
                &lwork, &info);
        ASSERT_EQ_INT(0, info, "shgeqz 2x2 info");
        ASSERT_EQ_FLT(alphar[0], 2.0f, 1.0E-6f, "shgeqz alphar0");
        ASSERT_EQ_FLT(alphar[1], 6.0f, 1.0E-6f, "shgeqz alphar1");
        ASSERT_EQ_FLT(alphai[0], 0.0f, 1.0E-6f, "shgeqz alphai0");
        ASSERT_EQ_FLT(alphai[1], 0.0f, 1.0E-6f, "shgeqz alphai1");
        ASSERT_EQ_FLT(beta[0], 4.0f, 1.0E-6f, "shgeqz beta0");
        ASSERT_EQ_FLT(beta[1], 3.0f, 1.0E-6f, "shgeqz beta1");
        ASSERT_EQ_FLT(q[0], 1.0f, 1.0E-6f, "shgeqz q00");
        ASSERT_EQ_FLT(q[3], 1.0f, 1.0E-6f, "shgeqz q11");
        ASSERT_EQ_FLT(z[0], 1.0f, 1.0E-6f, "shgeqz z00");
        ASSERT_EQ_FLT(z[3], 1.0f, 1.0E-6f, "shgeqz z11");
        ASSERT_EQ_FLT(work[0], 2.0f, 1.0E-6f, "shgeqz workspace");
    }
}

int main(void) {
    srand(42);
    test_shgeqz_basic();
    print_test_summary("shgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
