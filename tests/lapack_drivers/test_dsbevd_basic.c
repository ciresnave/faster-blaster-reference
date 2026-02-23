/* Test for dsbevd_ */
/* Banded symmetric eigenvalue divide-and-conquer (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dsbevd_(char* jobz, char* uplo, int* n, int* kd, double* ab, int* ldab, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* liwork, int* info);

static void test_dsbevd_basic(void) {
    TEST_SUITE("dsbevd_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    double ab[1] = {0.0};
    int ldab = 1;
    double w[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int liwork = 1;
    int info = 0;

        dsbevd_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
        ASSERT_TRUE(info == 0, "dsbevd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsbevd_basic();
    print_test_summary("dsbevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
