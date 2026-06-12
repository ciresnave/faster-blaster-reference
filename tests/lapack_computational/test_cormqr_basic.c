/* Deterministic tests for cormqr_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cormqr_basic(void) {
    TEST_SUITE("cormqr_ basic");

    TEST_CASE("Rejects negative m");
    {
        char side = 'L';
        char trans = 'N';
        int m = -1;
        int n = 1;
        int k = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "cormqr_ rejects negative m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        char side = 'L';
        char trans = 'C';
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = -1;
        int info = -1;
        float _Complex a[1] = {-2.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cormqr_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cormqr_ workspace query returns positive size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0e-6F, "cormqr_ workspace query keeps imaginary part zero");
    }

    TEST_CASE("Insufficient workspace is rejected");
    {
        char side = 'L';
        char trans = 'C';
        int m = 2;
        int n = 3;
        int k = 1;
        int lda = 2;
        int ldc = 2;
        int lwork = 2;
        int info = -1;
        float _Complex a[2] = {-2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex c[6] = {
            1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
            4.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I),
        };
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -12, "cormqr_ rejects insufficient workspace");
    }

    TEST_CASE("k zero leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 2;
        int info = -1;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex c[2] = {2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cormqr_ accepts k=0");
        ASSERT_EQ_FLT(crealf(c[0]), 2.0F, 1.0e-6F, "cormqr_ preserves first entry real part when k=0");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cormqr_ preserves first entry imaginary part when k=0");
        ASSERT_EQ_FLT(crealf(c[1]), 3.0F, 1.0e-6F, "cormqr_ preserves second entry real part when k=0");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "cormqr_ preserves second entry imaginary part when k=0");
    }

    TEST_CASE("Left conjugate-transpose scalar reflector uses implicit unit diagonal");
    {
        char side = 'L';
        char trans = 'C';
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {-2.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cormqr_ applies scalar Q^H reflector");
        ASSERT_EQ_FLT(crealf(c[0]), -5.0F, 1.0e-6F, "cormqr_ flips the scalar real part under Q^H");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cormqr_ keeps the scalar imaginary part zero under Q^H");
    }

    TEST_CASE("Right no-transpose scalar reflector uses implicit unit diagonal");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {-2.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        cormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cormqr_ applies scalar Q reflector from the right");
        ASSERT_EQ_FLT(crealf(c[0]), -5.0F, 1.0e-6F, "cormqr_ flips the scalar real part from the right");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cormqr_ keeps the scalar imaginary part zero from the right");
    }
}

int main(void) {
    srand(42);
    test_cormqr_basic();
    print_test_summary("cormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
