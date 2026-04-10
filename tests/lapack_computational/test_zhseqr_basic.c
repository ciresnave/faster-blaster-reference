/* Deterministic tests for zhseqr_ */
#include "../test_common.h"
#include <stdio.h>

extern void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                    double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info);

static void test_zhseqr_basic(void) {
    TEST_SUITE("zhseqr_ basic");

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
        double _Complex h[1] = {3.0 + 2.0 * _Complex_I};
        double _Complex w[1] = {0.0};
        double _Complex z[1] = {0.0};
        double _Complex work[1] = {0.0};

        zhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zhseqr invalid job info");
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
        double _Complex h[4] = {1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 2.0 - 1.0 * _Complex_I,
                                -4.0 + 3.0 * _Complex_I};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex work[1] = {0.0};

        zhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zhseqr workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 2.0, 1.0e-12, "zhseqr workspace query size real");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0e-12, "zhseqr workspace query size imag");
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
        double _Complex h[4] = {4.0 - 1.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, -2.0 + 5.0 * _Complex_I,
                                6.0 + 2.0 * _Complex_I};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex z[4] = {7.0, 7.0, 7.0, 7.0};
        double _Complex work[2] = {0.0, 0.0};

        zhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, z, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zhseqr Schur info");
        ASSERT_EQ_DBL(creal(w[0]), 4.0, 1.0e-12, "zhseqr first eigenvalue real");
        ASSERT_EQ_DBL(cimag(w[0]), -1.0, 1.0e-12, "zhseqr first eigenvalue imag");
        ASSERT_EQ_DBL(creal(w[1]), 6.0, 1.0e-12, "zhseqr second eigenvalue real");
        ASSERT_EQ_DBL(cimag(w[1]), 2.0, 1.0e-12, "zhseqr second eigenvalue imag");
        ASSERT_EQ_DBL(creal(z[0]), 1.0, 1.0e-12, "zhseqr z(1,1) real");
        ASSERT_EQ_DBL(cimag(z[0]), 0.0, 1.0e-12, "zhseqr z(1,1) imag");
        ASSERT_EQ_DBL(creal(z[3]), 1.0, 1.0e-12, "zhseqr z(2,2) real");
        ASSERT_EQ_DBL(cimag(z[3]), 0.0, 1.0e-12, "zhseqr z(2,2) imag");
    }
}

int main(void) {
    srand(42);
    test_zhseqr_basic();
    print_test_summary("zhseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
