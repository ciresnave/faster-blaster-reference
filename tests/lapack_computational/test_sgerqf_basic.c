/* Test for sgerqf_ - RQ factorization of a real matrix (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgerqf_input_validation(void) {
    TEST_SUITE("sgerqf_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        int m = -1;
        int n = 2;
        int lda = 1;
        int lwork = 4;
        int info = 0;
        float a[4] = {0.0f};
        float tau[2];
        float work[4];
        sgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "sgerqf_: m=-1 gives info < 0");
    }
}

static void test_sgerqf_workspace_query(void) {
    TEST_SUITE("sgerqf_ workspace query");
    TEST_CASE("lwork=-1 returns info=0 and optimal work size");
    {
        int m = 3;
        int n = 4;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        float a[12] = {0.0f};
        float tau[3];
        float work_q[1];
        sgerqf_(&m, &n, a, &lda, tau, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgerqf_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "sgerqf_: workspace query returns positive work size");
    }
}

static void test_sgerqf_factorization(void) {
    TEST_SUITE("sgerqf_ RQ factorization");
    TEST_CASE("Factor 2x2 identity matrix succeeds");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        /* Identity matrix (column-major): a[0]=1, a[1]=0, a[2]=0, a[3]=1 */
        float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float tau[2];
        float work_q[1];
        sgerqf_(&m, &n, a, &lda, tau, work_q, &lwork, &info);
        int opt = (int)work_q[0];
        if (opt < 1) {
            opt = 1;
        }
        float *work = (float *)malloc((size_t)opt * sizeof(float));
        float a2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        sgerqf_(&m, &n, a2, &lda, tau, work, &opt, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sgerqf_: factorization of 2x2 identity returns info=0");
    }
}

int main(void) {
    srand(42);
    test_sgerqf_input_validation();
    test_sgerqf_workspace_query();
    test_sgerqf_factorization();
    print_test_summary("sgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
