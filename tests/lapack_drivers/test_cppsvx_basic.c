/* Test for cppsvx_ */
/* Expert packed positive definite solver (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cppsvx_(char* fact, char* uplo, int* n, int* nrhs, float _Complex* ap, float _Complex* afp, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);

static void test_cppsvx_basic(void) {
    TEST_SUITE("cppsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    float _Complex ap[1] = {0.0f};
    float _Complex afp[1] = {0.0f};
    char equed = 'N';
    float s[1] = {0.0f};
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

        cppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "cppsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cppsvx_basic();
    print_test_summary("cppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
