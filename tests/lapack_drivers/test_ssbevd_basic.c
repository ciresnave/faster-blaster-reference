/* Test for ssbevd_ */
/* Banded symmetric eigenvalue divide-and-conquer (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbevd_(char* jobz, char* uplo, int* n, int* kd, float* ab, int* ldab, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* liwork, int* info);

static void test_ssbevd_basic(void) {
    TEST_SUITE("ssbevd_ basic");
    TEST_CASE("Basic callability test");
    {
    char jobz = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    float ab[1] = {0.0f};
    int ldab = 1;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int liwork = 1;
    int info = 0;

        ssbevd_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, &iwork, &liwork, &info);
        ASSERT_TRUE(info == 0, "ssbevd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_ssbevd_basic();
    print_test_summary("ssbevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
