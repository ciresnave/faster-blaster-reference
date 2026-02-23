/* Test for ssygvx_ */
/* Generalized symmetric eigenvalue (selected, real single) */
#include "../test_common.h"
#include <stdio.h>

extern void ssygvx_(int* itype, char* jobz, char* range, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* ifail, int* info);

static void test_ssygvx_basic(void) {
    TEST_SUITE("ssygvx_ basic");
    TEST_CASE("Basic callability test");
    {
    int itype = 1;
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float vl[1] = {0.0f};
    float vu[1] = {0.0f};
    int il = 1;
    int iu = 1;
    float abstol[1] = {0.0f};
    int m = 1;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail, &info);
        ASSERT_TRUE(info == 0, "ssygvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_ssygvx_basic();
    print_test_summary("ssygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
