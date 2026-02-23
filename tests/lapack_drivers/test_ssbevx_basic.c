/* Test for ssbevx_ */
/* Banded symmetric eigenvalue (selected, real single) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbevx_(char* jobz, char* range, char* uplo, int* n, int* kd, float* ab, int* ldab, float* q, int* ldq, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* iwork, int* ifail, int* info);

static void test_ssbevx_basic(void) {
    TEST_SUITE("ssbevx_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    float ab[1] = {0.0f};
    int ldab = 1;
    float q[1] = {0.0f};
    int ldq = 1;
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
    int iwork = 0;
    int ifail = 0;
    int info = 0;

        ssbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &iwork, &ifail, &info);
        ASSERT_TRUE(info == 0, "ssbevx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_ssbevx_basic();
    print_test_summary("ssbevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
