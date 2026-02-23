/* Test for cggevx_ */
/* Generalized eigenvalue with balancing/condition (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cggevx_(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, int* ilo, int* ihi, float* lscale, float* rscale, float* abnrm, float* bbnrm, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* bwork, int* info);

static void test_cggevx_basic(void) {
    TEST_SUITE("cggevx_ basic");
    TEST_CASE("Basic callability test");
    {
    char balanc = 'N';
    char jobvl = 'N';
    char jobvr = 'N';
    char sense = 'N';
    int n = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex alpha[1] = {0.0f};
    float _Complex beta[1] = {0.0f};
    float _Complex vl[1] = {0.0f};
    int ldvl = 1;
    float _Complex vr[1] = {0.0f};
    int ldvr = 1;
    int ilo = 1;
    int ihi = 1;
    float lscale[1] = {0.0f};
    float rscale[1] = {0.0f};
    float abnrm[1] = {0.0f};
    float bbnrm[1] = {0.0f};
    float rconde[1] = {0.0f};
    float rcondv[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int iwork = 0;
    int bwork = 0;
    int info = 0;

        cggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv, work, &lwork, rwork, &iwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "cggevx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cggevx_basic();
    print_test_summary("cggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
