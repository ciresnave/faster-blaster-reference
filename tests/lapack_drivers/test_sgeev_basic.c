/* Test for sgeev_ - compute eigenvalues of a real general matrix (single precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>


extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl,
                   float *vr, int *ldvr, float *work, int *lwork, int *info);

static void test_sgeev_input_validation(void) {
    TEST_SUITE("sgeev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, ldvl = 1, ldvr = 1, lwork = 64, info = 0;
        float a[1] = {1.0f};
        float wr[1], wi[1], vl[1], vr[1], work[64];
        char jobvl = 'N', jobvr = 'N';
        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "sgeev_: n=-1 gives info < 0");
    }
}

static void test_sgeev_diagonal_eigenvalues(void) {
    TEST_SUITE("sgeev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diag(3, 2) are {3.0, 2.0}, imaginary parts zero");
    {
        /* Workspace query */
        int n = 2, lda = 2, ldvl = 2, ldvr = 2, lwork = -1, info = 0;
        float a_q[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float wr_q[2], wi_q[2], vl_q[4], vr_q[4], work_q[1];
        char jobvl = 'N', jobvr = 'N';
        sgeev_(&jobvl, &jobvr, &n, a_q, &lda, wr_q, wi_q, vl_q, &ldvl, vr_q, &ldvr, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        float a[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float vl[4], vr[4];
        float *work = (float *)malloc(lwork_actual * sizeof(float));
        info = 0;
        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sgeev_: eigenvalue computation returns info=0");
        /* Eigenvalues of diag(3,2) are 3 and 2 in some order */
        int has_3 = (fabsf(wr[0] - 3.0f) < 1e-5f || fabsf(wr[1] - 3.0f) < 1e-5f);
        int has_2 = (fabsf(wr[0] - 2.0f) < 1e-5f || fabsf(wr[1] - 2.0f) < 1e-5f);
        ASSERT_TRUE(has_3, "sgeev_: eigenvalue 3.0 found");
        ASSERT_TRUE(has_2, "sgeev_: eigenvalue 2.0 found");
        ASSERT_EQ_FLT(wi[0], 0.0f, 1e-5f, "sgeev_: wi[0] = 0.0 (real eigenvalue)");
        ASSERT_EQ_FLT(wi[1], 0.0f, 1e-5f, "sgeev_: wi[1] = 0.0 (real eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_sgeev_input_validation();
    test_sgeev_diagonal_eigenvalues();
    print_test_summary("sgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
