/* Test for sppsvx_ */
/* Expert packed positive definite solver (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sppsvx_(char* fact, char* uplo, int* n, int* nrhs, float* ap, float* afp, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);

static void test_sppsvx_basic(void) {
    TEST_SUITE("sppsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    float ap[1] = {0.0f};
    float afp[1] = {0.0f};
    char equed = 'N';
    float s[1] = {0.0f};
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 0;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;

        sppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
        ASSERT_TRUE(info == 0, "sppsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sppsvx_basic();
    print_test_summary("sppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
