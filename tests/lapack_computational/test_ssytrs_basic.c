/* Test for ssytrs_ - solve symmetric system after Bunch-Kaufman factorization (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void ssytrf_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work, const int *lwork,
                    int *info);
extern void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
                    float *b, const int *ldb, int *info);

static void test_ssytrs_input_validation(void) {
    TEST_SUITE("ssytrs_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        const char uplo = 'U';
        const int n = -1;
        const int nrhs = 1;
        const int lda = 1;
        const int ldb = 1;
        int info = 0;
        float a[1] = {1.0f};
        int ipiv[1] = {1};
        float b[1] = {1.0f};
        ssytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "ssytrs_: n=-1 gives info < 0");
    }
}

static void test_ssytrs_solve(void) {
    TEST_SUITE("ssytrs_ solve Ax=b after factorization");
    TEST_CASE("Solve [4,2;2,3]x=[6;5] -> x=[1,1]");
    {
        /* Factor [4,2;2,3] then solve Ax=[6;5] -> x=[1,1] */
        const char uplo = 'U';
        const int n = 2;
        const int nrhs = 1;
        const int lda = 2;
        const int ldb = 2;
        const int lwork_q = -1;
        int info = 0;
        /* Column-major upper: a[0]=4, a[1]=0, a[2]=2, a[3]=3 */
        float a[4] = {4.0f, 0.0f, 2.0f, 3.0f};
        int ipiv[2] = {0, 0};
        float work_q[1];
        ssytrf_(&uplo, &n, a, &lda, ipiv, work_q, &lwork_q, &info);
        int lwork = (int)work_q[0];
        if (lwork < 1) {
            lwork = 1;
        }
        float *work = (float *)malloc((size_t)lwork * sizeof(float));
        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "ssytrs_: factorization succeeds");
        /* b = [6; 5] - right-hand side of A*x=[6;5], solution x=[1,1] */
        float b[2] = {6.0f, 5.0f};
        ssytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssytrs_: solve returns info=0");
        ASSERT_EQ_FLT(b[0], 1.0f, 1e-5f, "ssytrs_: x[0] = 1.0");
        ASSERT_EQ_FLT(b[1], 1.0f, 1e-5f, "ssytrs_: x[1] = 1.0");
    }
}

int main(void) {
    srand(42);
    test_ssytrs_input_validation();
    test_ssytrs_solve();
    print_test_summary("ssytrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
