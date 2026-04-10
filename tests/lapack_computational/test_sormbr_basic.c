/* Test for sormbr_ - apply bidiagonalization transformations (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void sormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);

static void test_sormbr_input_validation(void) {
    TEST_SUITE("sormbr_ input validation");
    TEST_CASE("invalid trans gives info=-3");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'X';
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 4;
        int info = 0;
        float a[1] = {1.0f};
        float tau[1] = {0.0f};
        float c[1] = {1.0f};
        float work[4];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "sormbr_: invalid trans gives info=-3");
    }
}

static void test_sormbr_workspace_query(void) {
    TEST_SUITE("sormbr_ workspace query");
    TEST_CASE("lwork=-1 returns info=0 and optimal work size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 4;
        int n = 4;
        int k = 2;
        int lda = 4;
        int ldc = 4;
        int lwork = -1;
        int info = 0;
        float a[16] = {0.0f};
        float tau[2] = {0.0f, 0.0f};
        float c[16] = {0.0f};
        float work_q[1];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormbr_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "sormbr_: workspace query returns positive work size");
    }
}

static void test_sormbr_identity(void) {
    TEST_SUITE("sormbr_ identity transformation");
    TEST_CASE("Apply zero-tau Q to identity -> identity unchanged");
    {
        /* With tau[0]=0, the Householder reflection is identity -> C unchanged */
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 2;
        int ldc = 2;
        int lwork = -1;
        int info = 0;
        float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float tau[1] = {0.0f};
        float c[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float work_q[1];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        int opt = (int)work_q[0];
        if (opt < 1) {
            opt = 1;
        }
        float *work = (float *)malloc((size_t)opt * sizeof(float));
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &opt, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sormbr_: identity transformation returns info=0");
        ASSERT_EQ_FLT(c[0], 1.0f, 1e-5f, "sormbr_: C[0,0] = 1.0 (unchanged)");
        ASSERT_EQ_FLT(c[1], 0.0f, 1e-5f, "sormbr_: C[1,0] = 0.0 (unchanged)");
        ASSERT_EQ_FLT(c[2], 0.0f, 1e-5f, "sormbr_: C[0,1] = 0.0 (unchanged)");
        ASSERT_EQ_FLT(c[3], 1.0f, 1e-5f, "sormbr_: C[1,1] = 1.0 (unchanged)");
    }
}

int main(void) {
    srand(42);
    test_sormbr_input_validation();
    test_sormbr_workspace_query();
    test_sormbr_identity();
    print_test_summary("sormbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
