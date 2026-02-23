/* Test for sgges_ */
/* Generalized Schur factorization (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sgges_(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, float* a, int* lda, float* b, int* ldb, int* sdim, float* alphar, float* alphai, float* beta, float* vsl, int* ldvsl, float* vsr, int* ldvsr, float* work, int* lwork, int* bwork, int* info);

static void test_sgges_basic(void) {
    TEST_SUITE("sgges_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvsl = 'N';
    char jobvsr = 'N';
    char sort = 'N';
    void *selctg = NULL;
    int n = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    int sdim = 0;
    float alphar[1] = {0.0f};
    float alphai[1] = {0.0f};
    float beta[1] = {0.0f};
    float vsl[1] = {0.0f};
    int ldvsl = 1;
    float vsr[1] = {0.0f};
    int ldvsr = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int bwork = 0;
    int info = 0;

        sgges_(&jobvsl, &jobvsr, &sort, selctg, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr, &ldvsr, work, &lwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "sgges_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sgges_basic();
    print_test_summary("sgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
