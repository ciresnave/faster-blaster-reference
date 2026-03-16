/* Test for dsyev_ - compute eigenvalues of a real symmetric matrix (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork, int *info);

static void test_dsyev_input_validation(void) {
    TEST_SUITE("dsyev_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, lda = 1, lwork = 64, info = 0;
        double a[1] = {1.0};
        double w[1] = {0.0};
        double work[64];
        char jobz = 'N', uplo = 'U';
        dsyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "dsyev_: n=-1 gives info < 0");
    }
}

static void test_dsyev_workspace_query(void) {
    TEST_SUITE("dsyev_ workspace query");
    TEST_CASE("lwork=-1 returns valid workspace size");
    {
        int n = 2, lda = 2, lwork = -1, info = 0;
        double a[4] = {1.0, 0.0, 0.0, 4.0};
        double w[2];
        double work_q[1];
        char jobz = 'N', uplo = 'U';
        dsyev_(&jobz, &uplo, &n, a, &lda, w, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyev_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0, "dsyev_: workspace query returns work[0] >= 1");
    }
}

static void test_dsyev_diagonal_eigenvalues(void) {
    TEST_SUITE("dsyev_ eigenvalue computation");
    TEST_CASE("Eigenvalues of diag(1, 4) are [1.0, 4.0] in ascending order");
    {
        int n = 2, lda = 2, lwork_q = -1, info = 0;
        double a_q[4] = {1.0, 0.0, 0.0, 4.0};
        double w_q[2];
        double work_size[1];
        char jobz = 'N', uplo = 'U';
        dsyev_(&jobz, &uplo, &n, a_q, &lda, w_q, work_size, &lwork_q, &info);
        int lwork_actual = (int)work_size[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        double a[4] = {1.0, 0.0, 0.0, 4.0};
        double w[2] = {0.0, 0.0};
        double *work = (double *)malloc(lwork_actual * sizeof(double));
        info = 0;
        dsyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dsyev_: eigenvalue computation returns info=0");
        ASSERT_EQ_DBL(w[0], 1.0, 1e-12, "dsyev_: w[0] = 1.0 (smallest eigenvalue)");
        ASSERT_EQ_DBL(w[1], 4.0, 1e-12, "dsyev_: w[1] = 4.0 (largest eigenvalue)");
    }
}

int main(void) {
    srand(42);
    test_dsyev_input_validation();
    test_dsyev_workspace_query();
    test_dsyev_diagonal_eigenvalues();
    print_test_summary("dsyev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
