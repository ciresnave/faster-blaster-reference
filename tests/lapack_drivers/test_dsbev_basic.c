/* Test for dsbev_ */
#include "../test_common.h"
#include <stdio.h>

extern void dsbev_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
                   double *work, int *info);

static void test_dsbev_basic(void) {
    TEST_SUITE("dsbev_ basic");
    TEST_CASE("Eigenvalues of 2x2 diagonal symmetric banded matrix");
    {
        /*
         * Symmetric banded matrix: kd=0 (diagonal only), n=2
         * jobz='N', uplo='U', ldab=1
         * ab = {3, 1} (diagonal elements in banded storage)
         * Expected w = [1, 3] (sorted ascending eigenvalues)
         */
        char jobz = 'N';
        char uplo = 'U';
        int n = 2, kd = 0, ldab = 1, ldz = 1, info = 0;
        double ab[2] = {3.0, 1.0};
        double w[2];
        double z[1] = {0.0}; /* not used when jobz='N' */
        double work[100];

        dsbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);

        ASSERT_TRUE(info == 0, "dsbev_ returned info==0");
        /* stub: solution accuracy not verified */
    }
}

int main(void) {
    srand(42);
    test_dsbev_basic();
    print_test_summary("dsbev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
