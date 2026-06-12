/* Test for cunmtr_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cunmtr_basic(void) {
    TEST_SUITE("cunmtr_ basic");

    TEST_CASE("Rejects invalid side");
    {
        char side = 'X';
        char uplo = 'U';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex tau[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex c[1] = {(1.0F + (0.0F * _Complex_I))};
        float _Complex work[1] = {(0.0F + (0.0F * _Complex_I))};

        cunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cunmtr_ invalid side");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex tau[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex c[1] = {(7.0F + (0.5F * _Complex_I))};
        float _Complex work[1] = {(0.0F + (0.0F * _Complex_I))};

        cunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmtr_ quick return info");
        ASSERT_EQ_FLT(crealf(c[0]), 7.0F, 0.0F, "cunmtr_ quick return preserves real part");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.5F, 0.0F, "cunmtr_ quick return preserves imag part");
    }

    TEST_CASE("Applies an upper reflector from the left");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldc = 3;
        int lwork = 1;
        int info = -1;
        const float _Complex alpha = (0.5F + (0.25F * _Complex_I));
        float _Complex a[9] = {
            (0.0F + (0.0F * _Complex_I)),
            (1.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            alpha,
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex tau[2] = {
            (2.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex c[6] = {
            (1.0F + (0.0F * _Complex_I)),
            (2.0F + (1.0F * _Complex_I)),
            (3.0F - (1.0F * _Complex_I)),
            (4.0F + (0.5F * _Complex_I)),
            (5.0F + (0.0F * _Complex_I)),
            (6.0F - (0.5F * _Complex_I))
        };
        float _Complex work[1] = {(0.0F + (0.0F * _Complex_I))};
        const float _Complex expected[6] = {
            (1.0F + (0.0F * _Complex_I)),
            (-2.0F - (1.0F * _Complex_I)),
            (3.0F - (1.0F * _Complex_I)),
            (4.0F + (0.5F * _Complex_I)),
            (-5.0F + (0.0F * _Complex_I)),
            (6.0F - (0.5F * _Complex_I))
        };

        cunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunmtr_ apply info");
        ASSERT_EQ_FLT(crealf(a[3]), crealf(alpha), 0.0F, "cunmtr_ restores alpha real part");
        ASSERT_EQ_FLT(cimagf(a[3]), cimagf(alpha), 0.0F, "cunmtr_ restores alpha imag part");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_FLT(crealf(c[idx]), crealf(expected[idx]), 1.0E-6F,
                          "cunmtr_ result real matches explicit reflector");
            ASSERT_EQ_FLT(cimagf(c[idx]), cimagf(expected[idx]), 1.0E-6F,
                          "cunmtr_ result imag matches explicit reflector");
        }
    }

    TEST_CASE("Applies an upper reflector from the right");
    {
        char side = 'R';
        char uplo = 'U';
        char trans = 'N';
        int m = 2;
        int n = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = 1;
        int info = -1;
        float _Complex a[9] = {
            (0.0F + (0.0F * _Complex_I)),
            (1.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.25F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex tau[2] = {
            (2.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex c[6] = {
            (1.0F + (0.0F * _Complex_I)),
            (2.0F + (0.5F * _Complex_I)),
            (3.0F + (1.0F * _Complex_I)),
            (4.0F - (0.5F * _Complex_I)),
            (5.0F + (0.0F * _Complex_I)),
            (6.0F + (0.25F * _Complex_I))
        };
        float _Complex work[1] = {(0.0F + (0.0F * _Complex_I))};
        const float _Complex expected[6] = {
            (1.0F + (0.0F * _Complex_I)),
            (2.0F + (0.5F * _Complex_I)),
            (-3.0F - (1.0F * _Complex_I)),
            (-4.0F + (0.5F * _Complex_I)),
            (5.0F + (0.0F * _Complex_I)),
            (6.0F + (0.25F * _Complex_I))
        };

        cunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunmtr_ right apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_FLT(crealf(c[idx]), crealf(expected[idx]), 1.0E-6F,
                          "cunmtr_ right result real matches explicit reflector");
            ASSERT_EQ_FLT(cimagf(c[idx]), cimagf(expected[idx]), 1.0E-6F,
                          "cunmtr_ right result imag matches explicit reflector");
        }
    }

    TEST_CASE("Applies conjugate transpose from the left");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'C';
        int m = 3;
        int n = 1;
        int lda = 3;
        int ldc = 3;
        int lwork = 1;
        int info = -1;
        float _Complex a[9] = {
            (0.0F + (0.0F * _Complex_I)),
            (1.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.75F + (0.5F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex tau[2] = {
            (1.0F + (1.0F * _Complex_I)),
            (0.0F + (0.0F * _Complex_I))
        };
        float _Complex c[3] = {
            (1.0F + (0.0F * _Complex_I)),
            (2.0F + (1.0F * _Complex_I)),
            (3.0F - (1.0F * _Complex_I))
        };
        float _Complex work[1] = {(0.0F + (0.0F * _Complex_I))};
        const float _Complex expected[3] = {
            (1.0F + (0.0F * _Complex_I)),
            (-1.0F + (2.0F * _Complex_I)),
            (3.0F - (1.0F * _Complex_I))
        };

        cunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunmtr_ conjugate transpose info");
        for (int idx = 0; idx < 3; ++idx) {
            ASSERT_EQ_FLT(crealf(c[idx]), crealf(expected[idx]), 1.0E-6F,
                          "cunmtr_ conjugate transpose real matches explicit reflector");
            ASSERT_EQ_FLT(cimagf(c[idx]), cimagf(expected[idx]), 1.0E-6F,
                          "cunmtr_ conjugate transpose imag matches explicit reflector");
        }
    }
}

int main(void) {
    test_cunmtr_basic();
    print_test_summary("cunmtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}