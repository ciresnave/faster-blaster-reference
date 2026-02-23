/* Test for zggevx_ */
/* Generalized eigenvalue with balancing/condition (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zggevx_(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, int* ilo, int* ihi, double* lscale, double* rscale, double* abnrm, double* bbnrm, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* bwork, int* info);

static void test_zggevx_basic(void) {
    TEST_SUITE("zggevx_ basic");
    TEST_CASE("Basic callability test");
    {
    char balanc = 'N';
    char jobvl = 'N';
    char jobvr = 'N';
    char sense = 'N';
    int n = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex alpha[1] = {0.0};
    double _Complex beta[1] = {0.0};
    double _Complex vl[1] = {0.0};
    int ldvl = 1;
    double _Complex vr[1] = {0.0};
    int ldvr = 1;
    int ilo = 1;
    int ihi = 1;
    double lscale[1] = {0.0};
    double rscale[1] = {0.0};
    double abnrm[1] = {0.0};
    double bbnrm[1] = {0.0};
    double rconde[1] = {0.0};
    double rcondv[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int iwork = 0;
    int bwork = 0;
    int info = 0;

        zggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv, work, &lwork, rwork, &iwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "zggevx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zggevx_basic();
    print_test_summary("zggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
