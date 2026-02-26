
/* Test for dgesvd_ - singular value decomposition */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>


extern void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
                    double *vt, int *ldvt, double *work, int *lwork, int *info);

static void test_dgesvd_basic(void) {
    TEST_SUITE("dgesvd_ basic");
    TEST_CASE("SVD of 2x2 diagonal matrix");
    {
        /* A = diag(3,1), singular values should be 3 and 1 */
        char jobu = 'N', jobvt = 'N';
        int m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 20, info = 0;
        double a[] = {3.0, 0.0, 0.0, 1.0}; /* col-major */
        double s[2], u[1], vt[1], work[20];

        dgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgesvd_ info==0");
        ASSERT_TRUE(fabs(s[0] - 3.0) < 1e-10, "dgesvd_ s[0]==3");
        ASSERT_TRUE(fabs(s[1] - 1.0) < 1e-10, "dgesvd_ s[1]==1");
    }
}

int main(void) {
    srand(42);
    test_dgesvd_basic();
    print_test_summary("dgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

