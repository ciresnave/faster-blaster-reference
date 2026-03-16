/* Test for sgesvd_ - singular value decomposition (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu,
                    float *vt, int *ldvt, float *work, int *lwork, int *info);

static void test_sgesvd_input_validation(void) {
    TEST_SUITE("sgesvd_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        int m = -1, n = 1, lda = 1, ldu = 1, ldvt = 1, lwork = 64, info = 0;
        float a[1] = {1.0f};
        float s[1], u[1], vt[1], work[64];
        char jobu = 'N', jobvt = 'N';
        sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "sgesvd_: m=-1 gives info < 0");
    }
}

static void test_sgesvd_diagonal_svd(void) {
    TEST_SUITE("sgesvd_ singular value decomposition");
    TEST_CASE("SVD of diag(3, 2): singular values [3.0, 2.0]");
    {
        /* Workspace query */
        int m = 2, n = 2, lda = 2, ldu = 2, ldvt = 2, lwork = -1, info = 0;
        float a_q[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float s_q[2], u_q[4], vt_q[4];
        float work_q[1];
        char jobu = 'N', jobvt = 'N';
        sgesvd_(&jobu, &jobvt, &m, &n, a_q, &lda, s_q, u_q, &ldu, vt_q, &ldvt, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        float a[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float s[2] = {0.0f, 0.0f};
        float *work = (float *)malloc(lwork_actual * sizeof(float));
        info = 0;
        sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u_q, &ldu, vt_q, &ldvt, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sgesvd_: SVD returns info=0");
        /* Singular values of diag(3,2) are 3 and 2 in descending order */
        ASSERT_EQ_FLT(s[0], 3.0f, 1e-5f, "sgesvd_: s[0] = 3.0 (largest singular value)");
        ASSERT_EQ_FLT(s[1], 2.0f, 1e-5f, "sgesvd_: s[1] = 2.0 (second singular value)");
    }
}

int main(void) {
    srand(42);
    test_sgesvd_input_validation();
    test_sgesvd_diagonal_svd();
    print_test_summary("sgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
