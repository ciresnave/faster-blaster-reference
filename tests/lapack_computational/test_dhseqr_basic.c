/* Deterministic tests for dhseqr_ */
#include "../test_common.h"
#include <stdio.h>

extern void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                    double *z, int *ldz, double *work, int *lwork, int *info);

static void test_dhseqr_basic(void) {
    TEST_SUITE("dhseqr_ basic");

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
        double h[1] = {3.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double z[1] = {0.0};
        double work[1] = {0.0};

        dhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dhseqr invalid compz info");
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
        double h[4] = {1.0, 0.0, 4.0, 6.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dhseqr workspace query info");
        ASSERT_EQ_DBL(work[0], 2.0, 1.0e-12, "dhseqr workspace query size");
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
        double h[4] = {3.0, 0.0, -2.0, 8.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[4] = {5.0, 5.0, 5.0, 5.0};
        double work[2] = {0.0, 0.0};

        dhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dhseqr Schur info");
        ASSERT_EQ_DBL(wr[0], 3.0, 1.0e-12, "dhseqr first eigenvalue");
        ASSERT_EQ_DBL(wr[1], 8.0, 1.0e-12, "dhseqr second eigenvalue");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0e-12, "dhseqr first imag part");
        ASSERT_EQ_DBL(wi[1], 0.0, 1.0e-12, "dhseqr second imag part");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0e-12, "dhseqr z(1,1)");
        ASSERT_EQ_DBL(z[1], 0.0, 1.0e-12, "dhseqr z(2,1)");
        ASSERT_EQ_DBL(z[2], 0.0, 1.0e-12, "dhseqr z(1,2)");
        ASSERT_EQ_DBL(z[3], 1.0, 1.0e-12, "dhseqr z(2,2)");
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
        double h[4] = {1.0, -3.0, 2.0, 4.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double work[2] = {0.0, 0.0};

        dhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dhseqr 2x2 block info");
        ASSERT_EQ_DBL(wr[0], 2.5, 1.0e-12, "dhseqr complex-pair real part 0");
        ASSERT_EQ_DBL(wr[1], 2.5, 1.0e-12, "dhseqr complex-pair real part 1");
        ASSERT_EQ_DBL(wi[0], 1.9364916731037085, 1.0e-12, "dhseqr complex-pair imag part 0");
        ASSERT_EQ_DBL(wi[1], -1.9364916731037085, 1.0e-12, "dhseqr complex-pair imag part 1");
    }
}

int main(void) {
    srand(42);
    test_dhseqr_basic();
    print_test_summary("dhseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
