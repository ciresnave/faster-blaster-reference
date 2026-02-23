/* Test for csysv_ */
/* Complex symmetric indefinite solver (single) */
#include "../test_common.h"
#include <stdio.h>

extern void csysv_(char* uplo, int* n, int* nrhs, float _Complex* a, int* lda, int* ipiv, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);

static void test_csysv_basic(void) {
    TEST_SUITE("csysv_ basic");
    TEST_CASE("Basic callability test");
    {
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int ipiv = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        csysv_(&uplo, &n, &nrhs, a, &lda, &ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "csysv_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_csysv_basic();
    print_test_summary("csysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
