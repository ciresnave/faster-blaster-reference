/* Test for dsbevx_ */
/* Banded symmetric eigenvalue (selected, real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dsbevx_(char* jobz, char* range, char* uplo, int* n, int* kd, double* ab, int* ldab, double* q, int* ldq, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* iwork, int* ifail, int* info);

static void test_dsbevx_basic(void) {
    TEST_SUITE("dsbevx_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    double ab[1] = {0.0};
    int ldab = 1;
    double q[1] = {0.0};
    int ldq = 1;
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
    int iwork = 0;
    int ifail = 0;
    int info = 0;

        dsbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &iwork, &ifail, &info);
        ASSERT_TRUE(info == 0, "dsbevx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsbevx_basic();
    print_test_summary("dsbevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
