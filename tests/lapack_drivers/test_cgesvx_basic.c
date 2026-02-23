/* Test for cgesvx_ */
/* Expert driver for complex general linear system (single) */
#include "../test_common.h"
#include <stdio.h>

extern void cgesvx_(char* fact, char* trans, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, int* ipiv, char* equed, float* r, float* c, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);

static void test_cgesvx_basic(void) {
    TEST_SUITE("cgesvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char trans = 'N';
    int n = 1;
    int nrhs = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex af[1] = {0.0f};
    int ldaf = 1;
    int ipiv = 0;
    char equed = 'N';
    float r[1] = {0.0f};
    float c[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex x[1] = {0.0f};
    int ldx = 0;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    float rwork[1] = {0.0f};
    int info = 0;

        cgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, &ipiv, &equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "cgesvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cgesvx_basic();
    print_test_summary("cgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
