/* Test for dgesvd_ - singular value decomposition (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
                    double *vt, int *ldvt, double *work, int *lwork, int *info);

static void test_dgesvd_input_validation(void) {
    TEST_SUITE("dgesvd_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        int m = -1, n = 1, lda = 1, ldu = 1, ldvt = 1, lwork = 64, info = 0;
        double a[1] = {1.0};
        double s[1], u[1], vt[1], work[64];
        char jobu = 'N', jobvt = 'N';
        dgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "dgesvd_: m=-1 gives info < 0");
    }
}

static void test_dgesvd_diagonal_svd(void) {
    TEST_SUITE("dgesvd_ singular value decomposition");
    TEST_CASE("SVD of diag(3, 2): singular values [3.0, 2.0]");
    {
        int m = 2, n = 2, lda = 2, ldu = 2, ldvt = 2, lwork = -1, info = 0;
        double a_q[4] = {3.0, 0.0, 0.0, 2.0};
        double s_q[2], u_q[4], vt_q[4];
        double work_q[1];
        char jobu = 'N', jobvt = 'N';
        dgesvd_(&jobu, &jobvt, &m, &n, a_q, &lda, s_q, u_q, &ldu, vt_q, &ldvt, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        double a[4] = {3.0, 0.0, 0.0, 2.0};
        double s[2] = {0.0, 0.0};
        double *work = (double *)malloc(lwork_actual * sizeof(double));
        info = 0;
        dgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u_q, &ldu, vt_q, &ldvt, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dgesvd_: SVD returns info=0");
        ASSERT_EQ_DBL(s[0], 3.0, 1e-12, "dgesvd_: s[0] = 3.0 (largest singular value)");
        ASSERT_EQ_DBL(s[1], 2.0, 1e-12, "dgesvd_: s[1] = 2.0 (second singular value)");
    }
}

int main(void) {
    srand(42);
    test_dgesvd_input_validation();
    test_dgesvd_diagonal_svd();
    print_test_summary("dgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
