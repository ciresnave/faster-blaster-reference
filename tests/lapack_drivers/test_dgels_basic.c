/* Test for dgels_ - least squares solve (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgels_(char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work,
                   int *lwork, int *info);

static void test_dgels_input_validation(void) {
    TEST_SUITE("dgels_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        int m = -1, n = 1, nrhs = 1, lda = 1, ldb = 1, lwork = 64, info = 0;
        double a[1] = {1.0};
        double b[1] = {1.0};
        double work[64];
        char trans = 'N';
        dgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "dgels_: m=-1 gives info < 0");
    }
}

static void test_dgels_overdetermined_solve(void) {
    TEST_SUITE("dgels_ overdetermined least squares");
    TEST_CASE("Solve [1; 2]*x = [2; 4] -> x = [2.0] (exact solution)");
    {
        int m = 2, n = 1, nrhs = 1, lda = 2, ldb = 2, lwork = -1, info = 0;
        double a_q[2] = {1.0, 2.0};
        double b_q[2] = {2.0, 4.0};
        double work_q[1];
        char trans = 'N';
        dgels_(&trans, &m, &n, &nrhs, a_q, &lda, b_q, &ldb, work_q, &lwork, &info);
        int lwork_actual = (int)work_q[0];
        if (lwork_actual < 1) {
            lwork_actual = 64;
        }

        double a[2] = {1.0, 2.0};
        double b[2] = {2.0, 4.0};
        double *work = (double *)malloc(lwork_actual * sizeof(double));
        info = 0;
        dgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork_actual, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "dgels_: overdetermined solve returns info=0");
        ASSERT_EQ_DBL(b[0], 2.0, 1e-12, "dgels_: x[0] = 2.0");
    }
}

int main(void) {
    srand(42);
    test_dgels_input_validation();
    test_dgels_overdetermined_solve();
    print_test_summary("dgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
