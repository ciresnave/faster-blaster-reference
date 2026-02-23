/* Test for zgges_ */
/* Generalized Schur factorization (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgges_(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);

static void test_zgges_basic(void) {
    TEST_SUITE("zgges_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvsl = 'N';
    char jobvsr = 'N';
    char sort = 'N';
    void *selctg = NULL;
    int n = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int sdim = 0;
    double _Complex alpha[1] = {0.0};
    double _Complex beta[1] = {0.0};
    double _Complex vsl[1] = {0.0};
    int ldvsl = 1;
    double _Complex vsr[1] = {0.0};
    int ldvsr = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int bwork = 0;
    int info = 0;

        zgges_(&jobvsl, &jobvsr, &sort, selctg, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, work, &lwork, rwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "zgges_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgges_basic();
    print_test_summary("zgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
