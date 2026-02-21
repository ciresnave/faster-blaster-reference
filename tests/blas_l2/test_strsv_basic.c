
/* Auto-generated test for strsv */
#include "../test_common.h"
#include <stdio.h>

extern void strsv_(char *uplo, char *trans, char *diag, int *n, float *a, int *lda, float *x, int *incx);

static void test_strsv_basic(void) {
    TEST_SUITE("strsv basic");

    TEST_CASE("solve lower-triangular system");
    {
        int n = 2, lda = 2, incx = 1;
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';

        /* L = [1 0; 2 3] stored column-major */
        float a[] = {1.0f, 2.0f, 0.0f, 3.0f};
        /* b = L * x_true where x_true = [1,1] -> b = [1,5] */
        float x[] = {1.0f, 5.0f}; /* input b, will be overwritten with solution */
        float expected[] = {1.0f, 1.0f};

        strsv_(&uplo, &trans, &diag, &n, a, &lda, x, &incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "strsv solve lower result");
    }

    TEST_CASE("solve upper-triangular transpose");
    {
        int n = 2, lda = 2, incx = 1;
        char uplo = 'U';
        char trans = 'T';
        char diag = 'N';

        /* U = [1 2; 0 3] stored column-major */
        float a[] = {1.0f, 0.0f, 2.0f, 3.0f};
        /* Solve U^T * x = b. Let x_true = [1,1], b = U^T * x_true
         * U^T = [[1,0],[2,3]], b = U^T*[1,1] = [1*1+0*1, 2*1+3*1] = [1,5] */
        float b[] = {1.0f, 5.0f}; /* [1,5] */
        float x[2] = {b[0], b[1]};
        float expected[] = {1.0f, 1.0f};

        strsv_(&uplo, &trans, &diag, &n, a, &lda, x, &incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "strsv upper transpose result");
    }
}

int main(void) {
    srand(42);
    test_strsv_basic();
    print_test_summary("strsv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
