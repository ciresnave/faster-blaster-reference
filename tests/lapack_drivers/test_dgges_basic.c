/* Test for dgges_ */
/* Generalized Schur factorization (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dgges_(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double* a, int* lda, double* b, int* ldb, int* sdim, double* alphar, double* alphai, double* beta, double* vsl, int* ldvsl, double* vsr, int* ldvsr, double* work, int* lwork, int* bwork, int* info);

static void test_dgges_basic(void) {
    TEST_SUITE("dgges_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvsl = 'N';
    char jobvsr = 'N';
    char sort = 'N';
    void *selctg = NULL;
    int n = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    int sdim = 0;
    double alphar[1] = {0.0};
    double alphai[1] = {0.0};
    double beta[1] = {0.0};
    double vsl[1] = {0.0};
    int ldvsl = 1;
    double vsr[1] = {0.0};
    int ldvsr = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int bwork = 0;
    int info = 0;

        dgges_(&jobvsl, &jobvsr, &sort, selctg, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr, &ldvsr, work, &lwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "dgges_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dgges_basic();
    print_test_summary("dgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
