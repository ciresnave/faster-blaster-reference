
/* Test for dgeev_ - non-symmetric eigenvalue decomposition */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>


extern void dgeev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *wr, double *wi, double *vl, int *ldvl,
                   double *vr, int *ldvr, double *work, int *lwork, int *info);

static void test_dgeev_basic(void) {
    TEST_SUITE("dgeev_ basic");
    TEST_CASE("Eigenvalues of 2x2 symmetric matrix [[2,1],[1,2]]");
    {
        /* A = [[2,1],[1,2]] col-major: eigenvalues are 1 and 3 */
        char jobvl = 'N', jobvr = 'N';
        int n = 2, lda = 2, ldvl = 1, ldvr = 1, lwork = 20, info = 0;
        double a[] = {2.0, 1.0, 1.0, 2.0};
        double wr[2], wi[2];
        double vl[1], vr[1], work[20];

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgeev_ info==0");
        /* Eigenvalues should be 1 and 3 (in some order) */
        double ev_sum = wr[0] + wr[1];
        double ev_prod = wr[0] * wr[1];
        ASSERT_TRUE(fabs(ev_sum - 4.0) < 1e-10, "dgeev_ eigenvalue sum == 4");
        ASSERT_TRUE(fabs(ev_prod - 3.0) < 1e-10, "dgeev_ eigenvalue product == 3");
    }
}

int main(void) {
    srand(42);
    test_dgeev_basic();
    print_test_summary("dgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

