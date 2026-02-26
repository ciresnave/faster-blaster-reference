/* Tests for clangt_ - norm of complex general tridiagonal matrix */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>

extern float clangt_(char *norm, int *n, float _Complex *dl,
                     float _Complex *d, float _Complex *du);

static void test_clangt_max_norm(void) {
    TEST_SUITE("clangt_ max norm");
    TEST_CASE("M-norm = max absolute element = 7");
    {
        char norm = 'M'; int n = 3;
        float _Complex dl[2] = { __builtin_complex(1.0f,0.0f), __builtin_complex(2.0f,0.0f) };
        float _Complex d[3]  = { __builtin_complex(3.0f,0.0f), __builtin_complex(4.0f,0.0f), __builtin_complex(5.0f,0.0f) };
        float _Complex du[2] = { __builtin_complex(6.0f,0.0f), __builtin_complex(7.0f,0.0f) };
        float result = clangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_FLT(result, 7.0f, 1e-5f, "M-norm = 7");
    }
}

static void test_clangt_one_norm(void) {
    TEST_SUITE("clangt_ 1-norm");
    TEST_CASE("1-norm: max column sum = 12");
    {
        char norm = '1'; int n = 3;
        float _Complex dl[2] = { __builtin_complex(1.0f,0.0f), __builtin_complex(2.0f,0.0f) };
        float _Complex d[3]  = { __builtin_complex(3.0f,0.0f), __builtin_complex(4.0f,0.0f), __builtin_complex(5.0f,0.0f) };
        float _Complex du[2] = { __builtin_complex(6.0f,0.0f), __builtin_complex(7.0f,0.0f) };
        float result = clangt_(&norm, &n, dl, d, du);
        /* col1: du[0]+d[1]+dl[1] = 6+4+2 = 12 */
        ASSERT_EQ_FLT(result, 12.0f, 1e-5f, "1-norm = 12");
    }
}

static void test_clangt_inf_norm(void) {
    TEST_SUITE("clangt_ inf-norm");
    TEST_CASE("I-norm: max row sum = 12");
    {
        char norm = 'I'; int n = 3;
        float _Complex dl[2] = { __builtin_complex(1.0f,0.0f), __builtin_complex(2.0f,0.0f) };
        float _Complex d[3]  = { __builtin_complex(3.0f,0.0f), __builtin_complex(4.0f,0.0f), __builtin_complex(5.0f,0.0f) };
        float _Complex du[2] = { __builtin_complex(6.0f,0.0f), __builtin_complex(7.0f,0.0f) };
        float result = clangt_(&norm, &n, dl, d, du);
        /* row1: dl[0]+d[1]+du[1] = 1+4+7 = 12 */
        ASSERT_EQ_FLT(result, 12.0f, 1e-5f, "I-norm = 12");
    }
}

static void test_clangt_frob_norm(void) {
    TEST_SUITE("clangt_ Frobenius norm");
    TEST_CASE("F-norm of 2x2 identity = sqrt(2)");
    {
        char norm = 'F'; int n = 2;
        float _Complex dl[1] = { __builtin_complex(0.0f,0.0f) };
        float _Complex d[2]  = { __builtin_complex(1.0f,0.0f), __builtin_complex(1.0f,0.0f) };
        float _Complex du[1] = { __builtin_complex(0.0f,0.0f) };
        float result = clangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_FLT(result, sqrtf(2.0f), 1e-5f, "F-norm of identity = sqrt(2)");
    }
}

static void test_clangt_complex_elements(void) {
    TEST_SUITE("clangt_ complex elements");
    TEST_CASE("M-norm with |3+4i|=5");
    {
        char norm = 'M'; int n = 1;
        float _Complex dl[1] = { __builtin_complex(0.0f,0.0f) };
        float _Complex d[1]  = { __builtin_complex(3.0f, 4.0f) };
        float _Complex du[1] = { __builtin_complex(0.0f,0.0f) };
        float result = clangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "|3+4i|=5");
    }
}

int main(void) {
    srand(42);
    test_clangt_max_norm();
    test_clangt_one_norm();
    test_clangt_inf_norm();
    test_clangt_frob_norm();
    test_clangt_complex_elements();
    print_test_summary("clangt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}