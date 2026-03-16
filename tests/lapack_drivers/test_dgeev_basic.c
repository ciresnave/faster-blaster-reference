/* Test for dgeev_ - compute eigenvalues of a real general matrix (double precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>


extern void dgeev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *wr, double *wi, double *vl, int *ldvl,
                   double *vr, int *ldvr, double *work, int *lwork, int *info);

static void test_dgeev_input_validation(void) {
    TEST_SUITE("dgeev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, ldvl = 1, ldvr = 1, lwork = 64, info = 0;
        double a[1] = {1.0};
        double wr[1], wi[1], vl[1], vr[1], work[64];
        char jobvl = 'N', jobvr = 'N';
        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "dgeev_: n=-1 gives info < 0");
    }
}

static void test_dgeev_diagonal_eigenvalues(void) {
    TEST_SUITE("dgeev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diag(3, 2) are {3.0, 2.0}, imaginary parts zero");
    {
        int n = 2, lda = 2, ldvl = 2, ldvr = 2, lwork = -1, info = 0;
        double a_q[4] = {3.0, 0.0, 0.0, 2.0};
        double wr_q[2], wi_q[2], vl_q[4], vr_q[4], work_q[1];
        char jobvl = 'N', jobvr = 'N';
        dgeev_(&jobvl, &jobvr, &n, a_q, &lda, wr_q, wi_q, vl_q, &ldvl, vr_q, &ldvr, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        double a[4] = {3.0, 0.0, 0.0, 2.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vl[4], vr[4];
        double *work = (double *)malloc(lwork_actual * sizeof(double));
        info = 0;
        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dgeev_: eigenvalue computation returns info=0");
        int has_3 = (fabs(wr[0] - 3.0) < 1e-12 || fabs(wr[1] - 3.0) < 1e-12);
        int has_2 = (fabs(wr[0] - 2.0) < 1e-12 || fabs(wr[1] - 2.0) < 1e-12);
        ASSERT_TRUE(has_3, "dgeev_: eigenvalue 3.0 found");
        ASSERT_TRUE(has_2, "dgeev_: eigenvalue 2.0 found");
        ASSERT_EQ_DBL(wi[0], 0.0, 1e-12, "dgeev_: wi[0] = 0.0 (real eigenvalue)");
        ASSERT_EQ_DBL(wi[1], 0.0, 1e-12, "dgeev_: wi[1] = 0.0 (real eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_dgeev_input_validation();
    test_dgeev_diagonal_eigenvalues();
    print_test_summary("dgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
