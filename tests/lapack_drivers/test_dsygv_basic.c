/* Test for dsygv_ */
/* Generalized symmetric eigenvalue (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dsygv_(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* info);

static void test_dsygv_basic(void) {
    TEST_SUITE("dsygv_ basic");
    TEST_CASE("Basic callability test");
    {
    int itype = 1;
    char jobz = 'N';
    char uplo = 'U';
    int n = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double w[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        dsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dsygv_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsygv_basic();
    print_test_summary("dsygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
