/* Test for spbsvx_ */
/* Expert banded positive definite solver (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void spbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, float* ab, int* ldab, float* afb, int* ldafb, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);

static void test_spbsvx_basic(void) {
    TEST_SUITE("spbsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    float ab[1] = {0.0f};
    int ldab = 1;
    float afb[1] = {0.0f};
    int ldafb = 1;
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

        spbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
        ASSERT_TRUE(info == 0, "spbsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_spbsvx_basic();
    print_test_summary("spbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
