/* Test for cpbsvx_ */
/* Expert banded positive definite solver (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cpbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, float _Complex* ab, int* ldab, float _Complex* afb, int* ldafb, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);

static void test_cpbsvx_basic(void) {
    TEST_SUITE("cpbsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    float _Complex ab[1] = {0.0f};
    int ldab = 1;
    float _Complex afb[1] = {0.0f};
    int ldafb = 1;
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

        cpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "cpbsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cpbsvx_basic();
    print_test_summary("cpbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
