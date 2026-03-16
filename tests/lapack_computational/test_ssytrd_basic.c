/* Test for ssytrd_ - reduce real symmetric matrix to tridiagonal form (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void ssytrd_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork,
                    int *info);

static void test_ssytrd_input_validation(void) {
    TEST_SUITE("ssytrd_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 4;
        int info = 0;
        float a[1] = {1.0f};
        float d[1];
        float e[1];
        float tau[1];
        float work[4];
        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "ssytrd_: n=-1 gives info < 0");
    }
}

static void test_ssytrd_workspace_query(void) {
    TEST_SUITE("ssytrd_ workspace query");
    TEST_CASE("lwork=-1 returns info=0 and optimal work size");
    {
        char uplo = 'U';
        int n = 4;
        int lda = 4;
        int lwork = -1;
        int info = 0;
        float a[16] = {0};
        float d[4];
        float e[3];
        float tau[3];
        float work_q[1];
        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ssytrd_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "ssytrd_: workspace query returns positive work size");
    }
}

static void test_ssytrd_2x2_reduction(void) {
    TEST_SUITE("ssytrd_ tridiagonalization");
    TEST_CASE("2x2 symmetric [4,2;2,3] is already tridiagonal -> d=[4,3], e=[2]");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        /* Column-major upper: A[0,0]=4, A[0,1]=2, A[1,1]=3 */
        float a[4] = {4.0f, 0.0f, 2.0f, 3.0f};
        float d[2];
        float e[1];
        float tau[1];
        float work_q[1];
        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work_q, &lwork, &info);
        int opt = (int)work_q[0];
        if (opt < 1) {
            opt = 1;
        }
        float *work = (float *)malloc((size_t)opt * sizeof(float));
        float a2[4] = {4.0f, 0.0f, 2.0f, 3.0f};
        ssytrd_(&uplo, &n, a2, &lda, d, e, tau, work, &opt, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "ssytrd_: 2x2 reduction returns info=0");
        ASSERT_EQ_FLT(d[0], 4.0f, 1e-5f, "ssytrd_: d[0] = 4.0");
        ASSERT_EQ_FLT(d[1], 3.0f, 1e-5f, "ssytrd_: d[1] = 3.0");
        ASSERT_EQ_FLT(e[0], 2.0f, 1e-5f, "ssytrd_: e[0] = 2.0");
    }
}

int main(void) {
    srand(42);
    test_ssytrd_input_validation();
    test_ssytrd_workspace_query();
    test_ssytrd_2x2_reduction();
    print_test_summary("ssytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
