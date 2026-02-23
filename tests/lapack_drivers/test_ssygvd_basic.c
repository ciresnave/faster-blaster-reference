/* Test for ssygvd_ */
/* Generalized symmetric eigenvalue divide-and-conquer (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void ssygvd_(int* itype, char* jobz, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* w, float* work, int* lwork, int* iwork, int* liwork, int* info);

static void test_ssygvd_basic(void) {
    TEST_SUITE("ssygvd_ basic");
    TEST_CASE("Basic callability test");
    {
    int itype = 1;
    char jobz = 'N';
    char uplo = 'U';
    int n = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float w[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int liwork = 1;
    int info = 0;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &iwork, &liwork, &info);
        ASSERT_TRUE(info == 0, "ssygvd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_ssygvd_basic();
    print_test_summary("ssygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
