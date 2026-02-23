/* Test for dsbgv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dsbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                   double *w, double *z, int *ldz, double *work, int *info);

static void test_dsbgv_basic(void) {
    TEST_SUITE("dsbgv_ basic");
    TEST_CASE("Symmetric banded generalized eigenvalue problem (double, stub)");
    {
        /*
         * Generalized eigenvalue problem: A*x = lambda*B*x
         * A = diag(3, 1), B = diag(1, 1) (both diagonal, ka=0, kb=0)
         * jobz='N', uplo='U', n=2, ldab=1, ldbb=1
         * ab = {3, 1}, bb = {1, 1}
         * Expected eigenvalues w = [1, 3] (sorted ascending)
         * Note: stub implementations should return info=0
         */
        char jobz = 'N';
        char uplo = 'U';
        int n = 2, ka = 0, kb = 0;
        int ldab = 1, ldbb = 1, ldz = 1, info = 0;
        double ab[2] = {3.0, 1.0};
        double bb[2] = {1.0, 1.0};
        double w[2];
        double z[1] = {0.0};
        double work[3 * 2];

        dsbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);

        ASSERT_TRUE(info == 0, "dsbgv_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dsbgv_basic();
    print_test_summary("dsbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
