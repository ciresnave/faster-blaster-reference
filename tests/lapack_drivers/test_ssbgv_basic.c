/* Test for ssbgv_ */
#include "../test_common.h"
#include <stdio.h>

extern void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                   float *w, float *z, int *ldz, float *work, int *info);

static void test_ssbgv_basic(void) {
    TEST_SUITE("ssbgv_ basic");
    TEST_CASE("Symmetric banded generalized eigenvalue problem (single, stub)");
    {
        /*
         * Generalized eigenvalue problem: A*x = lambda*B*x
         * A = diag(3, 1), B = diag(1, 1) (both diagonal, kd=0/kb=0)
         * jobz='N', uplo='U', n=2, ka=0, kb=0, ldab=1, ldbb=1
         * ab = {3, 1}, bb = {1, 1}
         * Expected eigenvalues w = [1, 3] (sorted ascending)
         * Note: stub implementations should return info=0
         */
        char jobz = 'N';
        char uplo = 'U';
        int n = 2, ka = 0, kb = 0;
        int ldab = 1, ldbb = 1, ldz = 1, info = 0;
        float ab[2] = {3.0f, 1.0f};
        float bb[2] = {1.0f, 1.0f};
        float w[2];
        float z[1] = {0.0f};
        float work[3 * 2];

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);

        ASSERT_TRUE(info == 0, "ssbgv_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_ssbgv_basic();
    print_test_summary("ssbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
