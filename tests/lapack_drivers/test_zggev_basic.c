/* Test for zggev_ */
/* Generalized eigenvalue (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zggev_(char* jobvl, char* jobvr, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, double _Complex* work, int* lwork, double* rwork, int* info);

static void test_zggev_basic(void) {
    TEST_SUITE("zggev_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvl = 'N';
    char jobvr = 'N';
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
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int info = 0;

        zggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);
        ASSERT_TRUE(info == 0, "zggev_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zggev_basic();
    print_test_summary("zggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
