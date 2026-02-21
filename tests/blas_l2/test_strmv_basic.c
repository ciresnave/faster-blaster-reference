
/* Auto-generated test for strmv */
#include "../test_common.h"
#include <stdio.h>

extern void strmv_(char *uplo, char *trans, char *diag, int *n, float *a, int *lda, float *x, int *incx);

static void test_strmv_basic(void) {
    TEST_SUITE("strmv basic");

    TEST_CASE("no-transpose small upper-triangular");
    {
        int n = 2, lda = 2, incx = 1;
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';

        /* A = [1 2; 0 3] stored column-major */
        float a[] = {1.0f, 0.0f, 2.0f, 3.0f};
        float x[] = {1.0f, 1.0f};
        float expected[] = {3.0f, 3.0f};

        strmv_(&uplo, &trans, &diag, &n, a, &lda, x, &incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "strmv upper no-trans result");
    }

    TEST_CASE("transpose small lower-triangular");
    {
        int n = 2, lda = 2, incx = 1;
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';

        /* A (lower) = [1 0; 2 3] stored column-major */
        float a[] = {1.0f, 2.0f, 0.0f, 3.0f};
        float x[] = {1.0f, 1.0f};
        /* compute expected for transposed multiplication: x := A^T * x
         * A_lower^T = [[1,2],[0,3]], x_new = [[1,2],[0,3]]*[1,1] = [3,3] */
        float expected[] = {3.0f, 3.0f}; /* [3,3] */

        strmv_(&uplo, &trans, &diag, &n, a, &lda, x, &incx);
        ASSERT_TRUE(compare_float_array(x, expected, n, 1e-6f), "strmv lower transpose result");
    }
}

int main(void) {
    srand(42);
    test_strmv_basic();
    print_test_summary("strmv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
