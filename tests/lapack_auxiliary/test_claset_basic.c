/* Tests for claset_ - initialize complex matrix to constants */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>
#ifndef I
#  define I _Complex_I
#endif

extern void claset_(char *uplo, int *m, int *n, float _Complex *alpha,
                    float _Complex *beta, float _Complex *a, int *lda);

static void test_claset_full(void) {
    TEST_SUITE("claset_ full matrix");
    TEST_CASE("Set 3x3 matrix: off-diag=alpha, diag=beta");
    {
        char uplo = 'N';
        int m = 3, n = 3, lda = 3;
        float _Complex a[9] = {__builtin_complex(0.0f,0.0f)};
        float _Complex alpha = __builtin_complex(2.0f, 3.0f);
        float _Complex beta  = __builtin_complex(5.0f, 0.0f);
        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);
        ASSERT_EQ_FLT(crealf(a[0]), 5.0f, 1e-6f, "diag [0,0] real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0f, 1e-6f, "diag [0,0] imag");
        ASSERT_EQ_FLT(crealf(a[4]), 5.0f, 1e-6f, "diag [1,1] real");
        ASSERT_EQ_FLT(crealf(a[8]), 5.0f, 1e-6f, "diag [2,2] real");
        ASSERT_EQ_FLT(crealf(a[1]), 2.0f, 1e-6f, "off-diag [1,0] real");
        ASSERT_EQ_FLT(cimagf(a[1]), 3.0f, 1e-6f, "off-diag [1,0] imag");
        ASSERT_EQ_FLT(crealf(a[3]), 2.0f, 1e-6f, "off-diag [0,1] real");
    }
}

static void test_claset_upper(void) {
    TEST_SUITE("claset_ upper triangle");
    TEST_CASE("Upper off-diag=alpha, diag=beta, lower unchanged");
    {
        char uplo = 'U';
        int m = 3, n = 3, lda = 3;
        float _Complex a[9];
        for (int i = 0; i < 9; i++) a[i] = __builtin_complex(-1.0f, 0.0f);
        float _Complex alpha = __builtin_complex(1.0f, 2.0f);
        float _Complex beta  = __builtin_complex(9.0f, 0.0f);
        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);
        ASSERT_EQ_FLT(crealf(a[0]), 9.0f, 1e-6f, "diag [0,0]");
        ASSERT_EQ_FLT(crealf(a[4]), 9.0f, 1e-6f, "diag [1,1]");
        ASSERT_EQ_FLT(crealf(a[8]), 9.0f, 1e-6f, "diag [2,2]");
        ASSERT_EQ_FLT(crealf(a[3]), 1.0f, 1e-6f, "upper [0,1] real");
        ASSERT_EQ_FLT(cimagf(a[3]), 2.0f, 1e-6f, "upper [0,1] imag");
        ASSERT_EQ_FLT(crealf(a[6]), 1.0f, 1e-6f, "upper [0,2] real");
        ASSERT_EQ_FLT(crealf(a[7]), 1.0f, 1e-6f, "upper [1,2] real");
        ASSERT_EQ_FLT(crealf(a[1]), -1.0f, 1e-6f, "lower [1,0] unchanged");
        ASSERT_EQ_FLT(crealf(a[5]), -1.0f, 1e-6f, "lower [2,1] unchanged");
    }
}

static void test_claset_lower(void) {
    TEST_SUITE("claset_ lower triangle");
    TEST_CASE("Lower off-diag=alpha, diag=beta, upper unchanged");
    {
        char uplo = 'L';
        int m = 3, n = 3, lda = 3;
        float _Complex a[9];
        for (int i = 0; i < 9; i++) a[i] = __builtin_complex(-1.0f, 0.0f);
        float _Complex alpha = __builtin_complex(3.0f, 0.0f);
        float _Complex beta  = __builtin_complex(7.0f, 0.0f);
        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);
        ASSERT_EQ_FLT(crealf(a[0]), 7.0f, 1e-6f, "diag [0,0]");
        ASSERT_EQ_FLT(crealf(a[4]), 7.0f, 1e-6f, "diag [1,1]");
        ASSERT_EQ_FLT(crealf(a[8]), 7.0f, 1e-6f, "diag [2,2]");
        ASSERT_EQ_FLT(crealf(a[1]), 3.0f, 1e-6f, "lower [1,0]");
        ASSERT_EQ_FLT(crealf(a[2]), 3.0f, 1e-6f, "lower [2,0]");
        ASSERT_EQ_FLT(crealf(a[5]), 3.0f, 1e-6f, "lower [2,1]");
        ASSERT_EQ_FLT(crealf(a[3]), -1.0f, 1e-6f, "upper [0,1] unchanged");
        ASSERT_EQ_FLT(crealf(a[7]), -1.0f, 1e-6f, "upper [1,2] unchanged");
    }
}

static void test_claset_zero_size(void) {
    TEST_SUITE("claset_ zero size");
    TEST_CASE("m=0 no crash");
    {
        char uplo = 'N'; int m = 0, n = 3, lda = 1;
        float _Complex alpha = __builtin_complex(1.0f, 0.0f);
        float _Complex beta  = __builtin_complex(2.0f, 0.0f);
        claset_(&uplo, &m, &n, &alpha, &beta, NULL, &lda);
        ASSERT_TRUE(1, "m=0 no crash");
    }
}

int main(void) {
    srand(42);
    test_claset_full();
    test_claset_upper();
    test_claset_lower();
    test_claset_zero_size();
    print_test_summary("claset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}