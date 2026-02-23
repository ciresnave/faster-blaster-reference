/* Test for cggev_ */
/* Generalized eigenvalue (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cggev_(char* jobvl, char* jobvr, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, float _Complex* work, int* lwork, float* rwork, int* info);

static void test_cggev_basic(void) {
    TEST_SUITE("cggev_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvl = 'N';
    char jobvr = 'N';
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
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int info = 0;

        cggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alpha, beta, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);
        ASSERT_TRUE(info == 0, "cggev_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cggev_basic();
    print_test_summary("cggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
