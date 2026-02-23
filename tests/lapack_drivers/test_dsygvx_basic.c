/* Test for dsygvx_ */
/* Generalized symmetric eigenvalue (selected, real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dsygvx_(int* itype, char* jobz, char* range, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* ifail, int* info);

static void test_dsygvx_basic(void) {
    TEST_SUITE("dsygvx_ basic");
    TEST_CASE("Basic callability test");
    {
    int itype = 1;
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double vl[1] = {0.0};
    double vu[1] = {0.0};
    int il = 1;
    int iu = 1;
    double abstol[1] = {0.0};
    int m = 1;
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail, &info);
        ASSERT_TRUE(info == 0, "dsygvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsygvx_basic();
    print_test_summary("dsygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
