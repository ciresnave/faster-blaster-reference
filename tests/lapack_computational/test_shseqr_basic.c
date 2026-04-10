/* Deterministic tests for shseqr_ */
#include "../test_common.h"
#include <stdio.h>

extern void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                    float *z, int *ldz, float *work, int *lwork, int *info);

static void test_shseqr_basic(void) {
    TEST_SUITE("shseqr_ basic");

    TEST_CASE("Rejects invalid job");
    {
        char job = 'X';
        char compz = 'N';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldz = 1;
        int lwork = 1;
        int info = 0;
        float h[1] = {2.0f};
        float wr[1] = {0.0f};
        float wi[1] = {0.0f};
        float z[1] = {0.0f};
        float work[1] = {0.0f};

        shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "shseqr invalid job info");
    }

    TEST_CASE("Workspace query reports requirement");
    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = -1;
        int info = 0;
        float h[4] = {1.0f, 0.0f, 3.0f, 2.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float work[1] = {0.0f};

        shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "shseqr workspace query info");
        ASSERT_EQ_FLT(work[0], 2.0f, 1.0e-6f, "shseqr workspace query size");
    }

    TEST_CASE("Returns Schur eigenvalues and initializes Z");
    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 2;
        int info = 0;
        float h[4] = {2.0f, 0.0f, 5.0f, 7.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float z[4] = {9.0f, 9.0f, 9.0f, 9.0f};
        float work[2] = {0.0f, 0.0f};

        shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "shseqr Schur info");
        ASSERT_EQ_FLT(wr[0], 2.0f, 1.0e-6f, "shseqr first eigenvalue");
        ASSERT_EQ_FLT(wr[1], 7.0f, 1.0e-6f, "shseqr second eigenvalue");
        ASSERT_EQ_FLT(wi[0], 0.0f, 1.0e-6f, "shseqr first eigenvalue imag");
        ASSERT_EQ_FLT(wi[1], 0.0f, 1.0e-6f, "shseqr second eigenvalue imag");
        ASSERT_EQ_FLT(z[0], 1.0f, 1.0e-6f, "shseqr z(1,1)");
        ASSERT_EQ_FLT(z[1], 0.0f, 1.0e-6f, "shseqr z(2,1)");
        ASSERT_EQ_FLT(z[2], 0.0f, 1.0e-6f, "shseqr z(1,2)");
        ASSERT_EQ_FLT(z[3], 1.0f, 1.0e-6f, "shseqr z(2,2)");
    }

    TEST_CASE("Handles 2x2 real block with complex pair");
    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = 2;
        int info = 0;
        float h[4] = {1.0f, -3.0f, 2.0f, 4.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float work[2] = {0.0f, 0.0f};

        shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "shseqr 2x2 block info");
        ASSERT_EQ_FLT(wr[0], 2.5f, 1.0e-5f, "shseqr complex-pair real part 0");
        ASSERT_EQ_FLT(wr[1], 2.5f, 1.0e-5f, "shseqr complex-pair real part 1");
        ASSERT_EQ_FLT(wi[0], 1.9364917f, 1.0e-5f, "shseqr complex-pair imag part 0");
        ASSERT_EQ_FLT(wi[1], -1.9364917f, 1.0e-5f, "shseqr complex-pair imag part 1");
    }
}

int main(void) {
    srand(42);
    test_shseqr_basic();
    print_test_summary("shseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
