/* Deterministic tests for chseqr_ */
#include "../test_common.h"
#include <stdio.h>

extern void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh, float _Complex *w,
                    float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);

static void test_chseqr_basic(void) {
    TEST_SUITE("chseqr_ basic");

    TEST_CASE("Rejects invalid compz");
    {
        char job = 'E';
        char compz = 'X';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldz = 1;
        int lwork = 1;
        int info = 0;
        float _Complex h[1] = {2.0f + 3.0f * _Complex_I};
        float _Complex w[1] = {0.0f};
        float _Complex z[1] = {0.0f};
        float _Complex work[1] = {0.0f};

        chseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "chseqr invalid compz info");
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
        float _Complex h[4] = {1.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 4.0f + 1.0f * _Complex_I,
                               3.0f - 2.0f * _Complex_I};
        float _Complex w[2] = {0.0f, 0.0f};
        float _Complex work[1] = {0.0f};

        chseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "chseqr workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 2.0f, 1.0e-6f, "chseqr workspace query size real");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0f, 1.0e-6f, "chseqr workspace query size imag");
    }

    TEST_CASE("Returns diagonal eigenvalues and initializes Z");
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
        float _Complex h[4] = {2.0f + 1.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 5.0f - 2.0f * _Complex_I,
                               -3.0f + 4.0f * _Complex_I};
        float _Complex w[2] = {0.0f, 0.0f};
        float _Complex z[4] = {9.0f, 9.0f, 9.0f, 9.0f};
        float _Complex work[2] = {0.0f, 0.0f};

        chseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "chseqr Schur info");
        ASSERT_EQ_FLT(crealf(w[0]), 2.0f, 1.0e-6f, "chseqr first eigenvalue real");
        ASSERT_EQ_FLT(cimagf(w[0]), 1.0f, 1.0e-6f, "chseqr first eigenvalue imag");
        ASSERT_EQ_FLT(crealf(w[1]), -3.0f, 1.0e-6f, "chseqr second eigenvalue real");
        ASSERT_EQ_FLT(cimagf(w[1]), 4.0f, 1.0e-6f, "chseqr second eigenvalue imag");
        ASSERT_EQ_FLT(crealf(z[0]), 1.0f, 1.0e-6f, "chseqr z(1,1) real");
        ASSERT_EQ_FLT(cimagf(z[0]), 0.0f, 1.0e-6f, "chseqr z(1,1) imag");
        ASSERT_EQ_FLT(crealf(z[3]), 1.0f, 1.0e-6f, "chseqr z(2,2) real");
        ASSERT_EQ_FLT(cimagf(z[3]), 0.0f, 1.0e-6f, "chseqr z(2,2) imag");
    }
}

int main(void) {
    srand(42);
    test_chseqr_basic();
    print_test_summary("chseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
