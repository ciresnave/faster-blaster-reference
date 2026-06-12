/* Test for clacrm_ */
#include "../test_common.h"
#include <stdio.h>

extern void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc);

static float _Complex make_complex(float re, float im) {
    float _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void test_clacrm_basic(void) {
    TEST_SUITE("clacrm_ basic");

    TEST_CASE("Multiplies a 2x2 complex matrix by a real matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        float _Complex a[4] = {
            make_complex(1.0f, 2.0f),
            make_complex(5.0f, 6.0f),
            make_complex(3.0f, 4.0f),
            make_complex(7.0f, 8.0f),
        };
        float b[4] = {2.0f, 1.0f, 0.0f, -1.0f};
        float _Complex c[4] = {0.0f, 0.0f, 0.0f, 0.0f};

        clacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 5.0f, 1.0e-5f, "c(1,1) real");
        ASSERT_EQ_FLT(cimagf(c[0]), 8.0f, 1.0e-5f, "c(1,1) imag");
        ASSERT_EQ_FLT(crealf(c[1]), 17.0f, 1.0e-5f, "c(2,1) real");
        ASSERT_EQ_FLT(cimagf(c[1]), 20.0f, 1.0e-5f, "c(2,1) imag");
        ASSERT_EQ_FLT(crealf(c[2]), -3.0f, 1.0e-5f, "c(1,2) real");
        ASSERT_EQ_FLT(cimagf(c[2]), -4.0f, 1.0e-5f, "c(1,2) imag");
        ASSERT_EQ_FLT(crealf(c[3]), -7.0f, 1.0e-5f, "c(2,2) real");
        ASSERT_EQ_FLT(cimagf(c[3]), -8.0f, 1.0e-5f, "c(2,2) imag");
    }

    TEST_CASE("Honors leading dimensions and preserves padding");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int ldb = 3;
        int ldc = 2;
        float _Complex a[2] = {make_complex(1.0f, 1.0f), make_complex(2.0f, -1.0f)};
        float b[6] = {2.0f, 3.0f, 99.0f, 1.0f, -2.0f, 88.0f};
        float _Complex c[4] = {
            make_complex(0.0f, 0.0f),
            make_complex(77.0f, 5.0f),
            make_complex(0.0f, 0.0f),
            make_complex(-11.0f, 4.0f),
        };

        clacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 8.0f, 1.0e-5f, "strided c(1,1) real");
        ASSERT_EQ_FLT(cimagf(c[0]), -1.0f, 1.0e-5f, "strided c(1,1) imag");
        ASSERT_EQ_FLT(crealf(c[2]), -3.0f, 1.0e-5f, "strided c(1,2) real");
        ASSERT_EQ_FLT(cimagf(c[2]), 3.0f, 1.0e-5f, "strided c(1,2) imag");
        ASSERT_EQ_FLT(crealf(c[1]), 77.0f, 1.0e-5f, "padding row 1 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 5.0f, 1.0e-5f, "padding row 1 imag");
        ASSERT_EQ_FLT(crealf(c[3]), -11.0f, 1.0e-5f, "padding row 2 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 4.0f, 1.0e-5f, "padding row 2 imag");
    }

    TEST_CASE("Quick return leaves output unchanged when n=0");
    {
        int m = 2;
        int n = 0;
        int lda = 2;
        int ldb = 1;
        int ldc = 2;
        float _Complex a[2] = {make_complex(1.0f, 0.0f), make_complex(2.0f, 0.0f)};
        float b[1] = {0.0f};
        float _Complex c[2] = {make_complex(9.0f, -2.0f), make_complex(-1.0f, 3.0f)};

        clacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 9.0f, 1.0e-5f, "quick return c(1) real");
        ASSERT_EQ_FLT(cimagf(c[0]), -2.0f, 1.0e-5f, "quick return c(1) imag");
        ASSERT_EQ_FLT(crealf(c[1]), -1.0f, 1.0e-5f, "quick return c(2) real");
        ASSERT_EQ_FLT(cimagf(c[1]), 3.0f, 1.0e-5f, "quick return c(2) imag");
    }
}

int main(void) {
    srand(42);
    test_clacrm_basic();
    print_test_summary("clacrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
