
/* Test for sgels_ - overdetermined/underdetermined least squares (single) */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>


extern void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
                   int *lwork, int *info);

static void test_sgels_basic(void) {
    TEST_SUITE("sgels_ basic");
    TEST_CASE("Overdetermined 3x2 least squares");
    {
        char trans = 'N';
        int m = 3, n = 2, nrhs = 1, lda = 3, ldb = 3, lwork = 20, info = 0;
        float a[] = {1.0f, 1.0f, 1.0f, 1.0f, 2.0f, 3.0f};
        float b[] = {6.0f, 5.0f, 7.0f, 0.0f};
        float work[20];

        sgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgels_ info==0");
        ASSERT_TRUE(fabsf(b[0] - 5.0f) < 1e-4f, "sgels_ x[0]==5");
        ASSERT_TRUE(fabsf(b[1] - 0.5f) < 1e-4f, "sgels_ x[1]==0.5");
    }
}

int main(void) {
    srand(42);
    test_sgels_basic();
    print_test_summary("sgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

