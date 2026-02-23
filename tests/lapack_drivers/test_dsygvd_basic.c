/* Test for dsygvd_ */
/* Generalized symmetric eigenvalue divide-and-conquer (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dsygvd_(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* iwork, int* liwork, int* info);

static void test_dsygvd_basic(void) {
    TEST_SUITE("dsygvd_ basic");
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
    int iwork = 0;
    int liwork = 1;
    int info = 0;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &iwork, &liwork, &info);
        ASSERT_TRUE(info == 0, "dsygvd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsygvd_basic();
    print_test_summary("dsygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
