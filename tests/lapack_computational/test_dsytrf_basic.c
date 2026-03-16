/* Test for dsytrf_ - Bunch-Kaufman factorization of real symmetric matrix (double) */
#include "../test_common.h"
#include <stdlib.h>

extern void dsytrf_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                    const int *lwork, int *info);

static void test_dsytrf_input_validation(void) {
    TEST_SUITE("dsytrf_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        const char uplo = 'U';
        const int n = -1;
        const int lda = 1;
        const int lwork = 4;
        int info = 0;
        double a[1] = {1.0};
        int ipiv[1] = {0};
        double work[4];
        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "dsytrf_: n=-1 gives info < 0");
    }
}

static void test_dsytrf_factorization(void) {
    TEST_SUITE("dsytrf_ Bunch-Kaufman factorization");
    TEST_CASE("Factor symmetric [4,2;2,3] succeeds (info=0)");
    {
        /* Column-major upper storage: A[0]=4, A[2]=2, A[3]=3 (A[1] unused) */
        const char uplo = 'U';
        const int n = 2;
        const int lda = 2;
        const int lwork_query = -1;
        int info = 0;
        double a[4] = {4.0, 0.0, 2.0, 3.0};
        int ipiv[2] = {0, 0};
        double work_q[1];
        dsytrf_(&uplo, &n, a, &lda, ipiv, work_q, &lwork_query, &info);
        ASSERT_EQ_INT(info, 0, "dsytrf_: workspace query returns info=0");
        int lwork = (int)work_q[0];
        if (lwork < 1) {
            lwork = 1;
        }
        double *work = (double *)malloc((size_t)lwork * sizeof(double));
        double a2[4] = {4.0, 0.0, 2.0, 3.0};
        dsytrf_(&uplo, &n, a2, &lda, ipiv, work, &lwork, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dsytrf_: factorization of [4,2;2,3] succeeds");
    }
}

int main(void) {
    srand(42);
    test_dsytrf_input_validation();
    test_dsytrf_factorization();
    print_test_summary("dsytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
