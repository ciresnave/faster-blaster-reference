/* Test for ssbev_ */
#include "../test_common.h"
#include <stdio.h>

extern void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz,
                   float *work, int *info);

static void test_ssbev_basic(void) {
    TEST_SUITE("ssbev_ basic");
    TEST_CASE("Eigenvalues of 2x2 diagonal symmetric banded matrix (single precision)");
    {
        /*
         * kd=0 (diagonal only), n=2, jobz='N', uplo='U', ldab=1
         * ab = {3, 1} (diagonal elements in banded storage)
         * Expected w = [1, 3] (sorted ascending)
         */
        char jobz = 'N';
        char uplo = 'U';
        int n = 2, kd = 0, ldab = 1, ldz = 1, info = 0;
        float ab[2] = {3.0f, 1.0f};
        float w[2];
        float z[1] = {0.0f}; /* not used when jobz='N' */
        float work[100];

        ssbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);

        ASSERT_TRUE(info == 0, "ssbev_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_ssbev_basic();
    print_test_summary("ssbev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
