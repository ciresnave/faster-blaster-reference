/* Test for zsysv_ */
/* Complex symmetric indefinite solver (double) */
#include "../test_common.h"
#include <stdio.h>

extern void zsysv_(char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, int* ipiv, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);

static void test_zsysv_basic(void) {
    TEST_SUITE("zsysv_ basic");
    TEST_CASE("Basic callability test");
    {
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int ipiv = 0;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        zsysv_(&uplo, &n, &nrhs, a, &lda, &ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zsysv_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zsysv_basic();
    print_test_summary("zsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
