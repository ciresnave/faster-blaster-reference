/* Tests for claswp_ - row interchanges on complex matrix */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>

extern void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2,
                    int *ipiv, int *incx);

static void test_claswp_swap_two_rows(void) {
    TEST_SUITE("claswp_ swap rows");
    TEST_CASE("Swap rows 1 and 2 of 3x2 matrix (col-major)");
    {
        int n = 2, lda = 3, k1 = 1, k2 = 2, incx = 1;
        float _Complex a[6] = {
            __builtin_complex(1.0f,0.0f), __builtin_complex(2.0f,0.0f),
            __builtin_complex(3.0f,0.0f), __builtin_complex(4.0f,0.0f),
            __builtin_complex(5.0f,0.0f), __builtin_complex(6.0f,0.0f)
        };
        int ipiv[3] = {2, 2, 3};
        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);
        /* After: ipiv[0]=2 swaps rows 0 and 1 (0-based); ipiv[1]=2 leaves row1 */
        ASSERT_EQ_FLT(crealf(a[0]), 2.0f, 1e-6f, "after swap row0col0=2");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0f, 1e-6f, "after swap row1col0=1");
        ASSERT_EQ_FLT(crealf(a[3]), 5.0f, 1e-6f, "after swap row0col1=5");
        ASSERT_EQ_FLT(crealf(a[4]), 4.0f, 1e-6f, "after swap row1col1=4");
        ASSERT_EQ_FLT(crealf(a[2]), 3.0f, 1e-6f, "row2 col0 unchanged");
        ASSERT_EQ_FLT(crealf(a[5]), 6.0f, 1e-6f, "row2 col1 unchanged");
    }
}

static void test_claswp_identity_pivot(void) {
    TEST_SUITE("claswp_ identity pivot");
    TEST_CASE("ipiv=identity: matrix unchanged");
    {
        int n = 2, lda = 2, k1 = 1, k2 = 2, incx = 1;
        float _Complex a[4] = {
            __builtin_complex(1.0f,1.0f), __builtin_complex(2.0f,2.0f),
            __builtin_complex(3.0f,3.0f), __builtin_complex(4.0f,4.0f)
        };
        int ipiv[2] = {1, 2};
        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);
        ASSERT_EQ_FLT(crealf(a[0]), 1.0f, 1e-6f, "a[0] unchanged");
        ASSERT_EQ_FLT(crealf(a[1]), 2.0f, 1e-6f, "a[1] unchanged");
        ASSERT_EQ_FLT(crealf(a[2]), 3.0f, 1e-6f, "a[2] unchanged");
        ASSERT_EQ_FLT(crealf(a[3]), 4.0f, 1e-6f, "a[3] unchanged");
    }
}

static void test_claswp_n_zero(void) {
    TEST_SUITE("claswp_ n=0");
    TEST_CASE("n=0 quick-return no crash");
    {
        int n = 0, lda = 1, k1 = 1, k2 = 1, incx = 1;
        float _Complex a[1] = {__builtin_complex(0.0f,0.0f)};
        int ipiv[1] = {1};
        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);
        ASSERT_TRUE(1, "n=0 no crash");
    }
}

int main(void) {
    srand(42);
    test_claswp_swap_two_rows();
    test_claswp_identity_pivot();
    test_claswp_n_zero();
    print_test_summary("claswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}