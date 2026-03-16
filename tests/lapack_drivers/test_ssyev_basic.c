/* Test for ssyev_ - compute eigenvalues of a real symmetric matrix (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);

static void test_ssyev_input_validation(void) {
    TEST_SUITE("ssyev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, lwork = 64, info = 0;
        float a[1] = {1.0f};
        float w[1] = {0.0f};
        float work[64];
        char jobz = 'N', uplo = 'U';
        ssyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "ssyev_: n=-1 gives info < 0");
    }
}

static void test_ssyev_workspace_query(void) {
    TEST_SUITE("ssyev_ workspace query");
    TEST_CASE("lwork=-1 returns valid workspace size in work[0]");
    {
        int n = 2, lda = 2, lwork = -1, info = 0;
        float a[4] = {1.0f, 0.0f, 0.0f, 4.0f};
        float w[2];
        float work_q[1];
        char jobz = 'N', uplo = 'U';
        ssyev_(&jobz, &uplo, &n, a, &lda, w, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyev_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "ssyev_: workspace query returns work[0] >= 1");
    }
}

static void test_ssyev_diagonal_eigenvalues(void) {
    TEST_SUITE("ssyev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diag(1, 4) are [1.0, 4.0] in ascending order");
    {
        /* First do workspace query */
        int n = 2, lda = 2, lwork_q = -1, info = 0;
        float a_q[4] = {1.0f, 0.0f, 0.0f, 4.0f};
        float w_q[2];
        float work_size[1];
        char jobz = 'N', uplo = 'U';
        ssyev_(&jobz, &uplo, &n, a_q, &lda, w_q, work_size, &lwork_q, &info);
        int lwork_actual = (int)work_size[0];
        if (lwork_actual < 1)
            lwork_actual = 64;

        /* Now compute eigenvalues */
        float a[4] = {1.0f, 0.0f, 0.0f, 4.0f};
        float w[2] = {0.0f, 0.0f};
        float *work = (float *)malloc(lwork_actual * sizeof(float));
        info = 0;
        ssyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "ssyev_: eigenvalue computation returns info=0");
        ASSERT_EQ_FLT(w[0], 1.0f, 1e-5f, "ssyev_: w[0] = 1.0 (smallest eigenvalue)");
        ASSERT_EQ_FLT(w[1], 4.0f, 1e-5f, "ssyev_: w[1] = 4.0 (largest eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_ssyev_input_validation();
    test_ssyev_workspace_query();
    test_ssyev_diagonal_eigenvalues();
    print_test_summary("ssyev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
