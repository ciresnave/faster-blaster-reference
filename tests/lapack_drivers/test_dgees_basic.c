/* Test for dgees_ - compute Schur factorization (double precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>


extern void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n, double *a, int *lda,
                   int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *work, int *lwork, int *bwork,
                   int *info);

static void test_dgees_input_validation(void) {
    TEST_SUITE("dgees_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, ldvs = 1, sdim = 0, lwork = 64, info = 0;
        double a[1] = {1.0};
        double wr[1], wi[1], vs[1], work[64];
        int bwork[1];
        char jobvs = 'N', sort = 'N';
        dgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
        ASSERT_TRUE(info < 0, "dgees_: n=-1 gives info < 0");
    }
}

static void test_dgees_diagonal_schur(void) {
    TEST_SUITE("dgees_ Schur factorization");
    TEST_CASE("Schur factors of diag(3, 2): eigenvalues {3.0, 2.0}, wi=[0,0]");
    {
        int n = 2, lda = 2, ldvs = 2, sdim = 0, lwork = -1, info = 0;
        double a_q[4] = {3.0, 0.0, 0.0, 2.0};
        double wr_q[2], wi_q[2], vs_q[4];
        double work_q[1];
        int bwork_q[2];
        char jobvs = 'N', sort = 'N';
        dgees_(&jobvs, &sort, NULL, &n, a_q, &lda, &sdim, wr_q, wi_q, vs_q, &ldvs, work_q, &lwork, bwork_q, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        double a[4] = {3.0, 0.0, 0.0, 2.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vs[4];
        int bwork[2];
        double *work = (double *)malloc(lwork_actual * sizeof(double));
        info = 0;
        dgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork_actual, bwork, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dgees_: Schur factorization returns info=0");
        int has_3 = (fabs(wr[0] - 3.0) < 1e-12 || fabs(wr[1] - 3.0) < 1e-12);
        int has_2 = (fabs(wr[0] - 2.0) < 1e-12 || fabs(wr[1] - 2.0) < 1e-12);
        ASSERT_TRUE(has_3, "dgees_: eigenvalue 3.0 found in wr");
        ASSERT_TRUE(has_2, "dgees_: eigenvalue 2.0 found in wr");
        ASSERT_EQ_DBL(wi[0], 0.0, 1e-12, "dgees_: wi[0] = 0.0");
        ASSERT_EQ_DBL(wi[1], 0.0, 1e-12, "dgees_: wi[1] = 0.0");
    }
}

int main(void) {
    srand(42);
    test_dgees_input_validation();
    test_dgees_diagonal_schur();
    print_test_summary("dgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
