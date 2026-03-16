/* Test for sgees_ - compute Schur factorization (single precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>


extern void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), int *n, float *a, int *lda,
                   int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *work, int *lwork, int *bwork,
                   int *info);

static void test_sgees_input_validation(void) {
    TEST_SUITE("sgees_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, ldvs = 1, sdim = 0, lwork = 64, info = 0;
        float a[1] = {1.0f};
        float wr[1], wi[1], vs[1], work[64];
        int bwork[1];
        char jobvs = 'N', sort = 'N';
        sgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
        ASSERT_TRUE(info < 0, "sgees_: n=-1 gives info < 0");
    }
}

static void test_sgees_diagonal_schur(void) {
    TEST_SUITE("sgees_ Schur factorization");
    TEST_CASE("Schur factors of diag(3, 2): eigenvalues {3.0, 2.0}, wi=[0,0]");
    {
        /* Workspace query */
        int n = 2, lda = 2, ldvs = 2, sdim = 0, lwork = -1, info = 0;
        float a_q[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float wr_q[2], wi_q[2], vs_q[4];
        float work_q[1];
        int bwork_q[2];
        char jobvs = 'N', sort = 'N';
        sgees_(&jobvs, &sort, NULL, &n, a_q, &lda, &sdim, wr_q, wi_q, vs_q, &ldvs, work_q, &lwork, bwork_q, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        float a[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float vs[4];
        int bwork[2];
        float *work = (float *)malloc(lwork_actual * sizeof(float));
        info = 0;
        sgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork_actual, bwork, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sgees_: Schur factorization returns info=0");
        int has_3 = (fabsf(wr[0] - 3.0f) < 1e-5f || fabsf(wr[1] - 3.0f) < 1e-5f);
        int has_2 = (fabsf(wr[0] - 2.0f) < 1e-5f || fabsf(wr[1] - 2.0f) < 1e-5f);
        ASSERT_TRUE(has_3, "sgees_: eigenvalue 3.0 found in wr");
        ASSERT_TRUE(has_2, "sgees_: eigenvalue 2.0 found in wr");
        ASSERT_EQ_FLT(wi[0], 0.0f, 1e-5f, "sgees_: wi[0] = 0.0");
        ASSERT_EQ_FLT(wi[1], 0.0f, 1e-5f, "sgees_: wi[1] = 0.0");
    }
}

int main(void) {
    srand(42);
    test_sgees_input_validation();
    test_sgees_diagonal_schur();
    print_test_summary("sgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
