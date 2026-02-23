/* Test for cggesx_ */
/* Generalized Schur with condition (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cggesx_(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* liwork, int* bwork, int* info);

static void test_cggesx_basic(void) {
    TEST_SUITE("cggesx_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobvsl = 'N';
    char jobvsr = 'N';
    char sort = 'N';
    void *selctg = NULL;
    char sense = 'N';
    int n = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int sdim = 0;
    float _Complex alpha[1] = {0.0f};
    float _Complex beta[1] = {0.0f};
    float _Complex vsl[1] = {0.0f};
    int ldvsl = 1;
    float _Complex vsr[1] = {0.0f};
    int ldvsr = 1;
    float rconde[1] = {0.0f};
    float rcondv[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int iwork = 0;
    int liwork = 1;
    int bwork = 0;
    int info = 0;

        cggesx_(&jobvsl, &jobvsr, &sort, selctg, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, rwork, &iwork, &liwork, &bwork, &info);
        ASSERT_TRUE(info == 0, "cggesx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cggesx_basic();
    print_test_summary("cggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
