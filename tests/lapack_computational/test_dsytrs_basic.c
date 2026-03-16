/* Test for dsytrs_ - solve symmetric system after Bunch-Kaufman factorization (double) */
#include "../test_common.h"
#include <stdlib.h>

extern void dsytrf_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                    const int *lwork, int *info);
extern void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);

static void test_dsytrs_input_validation(void) {
    TEST_SUITE("dsytrs_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        const char uplo = 'U';
        const int n = -1;
        const int nrhs = 1;
        const int lda = 1;
        const int ldb = 1;
        int info = 0;
        double a[1] = {1.0};
        int ipiv[1] = {1};
        double b[1] = {1.0};
        dsytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "dsytrs_: n=-1 gives info < 0");
    }
}

static void test_dsytrs_solve(void) {
    TEST_SUITE("dsytrs_ solve Ax=b after factorization");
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
        double a[4] = {4.0, 0.0, 2.0, 3.0};
        int ipiv[2] = {0, 0};
        double work_q[1];
        dsytrf_(&uplo, &n, a, &lda, ipiv, work_q, &lwork_q, &info);
        int lwork = (int)work_q[0];
        if (lwork < 1) {
            lwork = 1;
        }
        double *work = (double *)malloc((size_t)lwork * sizeof(double));
        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dsytrs_: factorization succeeds");
        /* b = [6; 5] - right-hand side of A*x=[6;5], solution x=[1,1] */
        double b[2] = {6.0, 5.0};
        dsytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dsytrs_: solve returns info=0");
        ASSERT_EQ_DBL(b[0], 1.0, 1e-12, "dsytrs_: x[0] = 1.0");
        ASSERT_EQ_DBL(b[1], 1.0, 1e-12, "dsytrs_: x[1] = 1.0");
    }
}

int main(void) {
    srand(42);
    test_dsytrs_input_validation();
    test_dsytrs_solve();
    print_test_summary("dsytrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
