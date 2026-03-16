/* Test for sgels_ - least squares solve (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
                   int *lwork, int *info);

static void test_sgels_input_validation(void) {
    TEST_SUITE("sgels_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        int m = -1, n = 1, nrhs = 1, lda = 1, ldb = 1, lwork = 64, info = 0;
        float a[1] = {1.0f};
        float b[1] = {1.0f};
        float work[64];
        char trans = 'N';
        sgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "sgels_: m=-1 gives info < 0");
    }
}

static void test_sgels_workspace_query(void) {
    TEST_SUITE("sgels_ workspace query");
    TEST_CASE("lwork=-1 returns valid workspace size");
    {
        int m = 2, n = 1, nrhs = 1, lda = 2, ldb = 2, lwork = -1, info = 0;
        float a[2] = {1.0f, 2.0f};
        float b[2] = {2.0f, 4.0f};
        float work_q[1];
        char trans = 'N';
        sgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgels_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "sgels_: workspace query returns work[0] >= 1");
    }
}

static void test_sgels_overdetermined_solve(void) {
    TEST_SUITE("sgels_ overdetermined least squares");
    TEST_CASE("Solve [1; 2]*x = [2; 4] -> x = [2.0] (exact solution)");
    {
        /* Workspace query */
        int m = 2, n = 1, nrhs = 1, lda = 2, ldb = 2, lwork = -1, info = 0;
        float a_q[2] = {1.0f, 2.0f};
        float b_q[2] = {2.0f, 4.0f};
        float work_q[1];
        char trans = 'N';
        sgels_(&trans, &m, &n, &nrhs, a_q, &lda, b_q, &ldb, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        float a[2] = {1.0f, 2.0f};
        float b[2] = {2.0f, 4.0f};
        float *work = (float *)malloc(lwork_actual * sizeof(float));
        info = 0;
        sgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sgels_: overdetermined solve returns info=0");
        /* b[0] is overwritten with x[0], the solution */
        ASSERT_EQ_FLT(b[0], 2.0f, 1e-5f, "sgels_: x[0] = 2.0");
    }
}

int main(void) {
    srand(42);
    test_sgels_input_validation();
    test_sgels_workspace_query();
    test_sgels_overdetermined_solve();
    print_test_summary("sgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
