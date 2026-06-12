/* Deterministic tests for cunmqr_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complex_close_f(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void test_cunmqr_basic(void) {
    TEST_SUITE("cunmqr_ basic");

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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "cunmqr_ rejects negative m");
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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmqr_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cunmqr_ workspace query returns positive size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0e-6F, "cunmqr_ workspace query keeps imaginary part zero");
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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -12, "cunmqr_ rejects insufficient workspace");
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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmqr_ accepts k=0");
        ASSERT_EQ_FLT(crealf(c[0]), 2.0F, 1.0e-6F, "cunmqr_ preserves first entry real part when k=0");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cunmqr_ preserves first entry imaginary part when k=0");
        ASSERT_EQ_FLT(crealf(c[1]), 3.0F, 1.0e-6F, "cunmqr_ preserves second entry real part when k=0");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "cunmqr_ preserves second entry imaginary part when k=0");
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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmqr_ applies scalar Q^H reflector");
        ASSERT_EQ_FLT(crealf(c[0]), -5.0F, 1.0e-6F, "cunmqr_ flips the scalar real part under Q^H");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cunmqr_ keeps the scalar imaginary part zero under Q^H");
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

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmqr_ applies scalar Q reflector from the right");
        ASSERT_EQ_FLT(crealf(c[0]), -5.0F, 1.0e-6F, "cunmqr_ flips the scalar real part from the right");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "cunmqr_ keeps the scalar imaginary part zero from the right");
    }

    TEST_CASE("Left no-transpose applies multiple reflectors in LAPACK order");
    {
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldc = 3;
        int lwork = 2;
        int info = -1;
        float _Complex a[6] = {
            0.0F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
            0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
        };
        float _Complex tau[2] = {1.0F + 0.0F * _Complex_I, 0.4F + 0.0F * _Complex_I};
        float _Complex c[6] = {
            1.0F + 1.0F * _Complex_I, 3.0F - 1.0F * _Complex_I, 5.0F + 2.0F * _Complex_I,
            2.0F - 0.5F * _Complex_I, 4.0F + 0.25F * _Complex_I, 6.0F - 2.0F * _Complex_I,
        };
        float _Complex expected[6];
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        memcpy(expected, c, sizeof(c));

        for (int column = 0; column < n; ++column) {
            float _Complex projection = (expected[1 + column * ldc] + 2.0F * expected[2 + column * ldc]) * tau[1];

            expected[1 + column * ldc] -= projection;
            expected[2 + column * ldc] -= projection * 2.0F;
        }

        for (int column = 0; column < n; ++column) {
            float _Complex projection = (expected[0 + column * ldc] + expected[1 + column * ldc]) * tau[0];

            expected[0 + column * ldc] -= projection;
            expected[1 + column * ldc] -= projection;
        }

        cunmqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmqr_ multi-reflector info");
        for (int index = 0; index < 6; ++index) {
            assert_complex_close_f(c[index], expected[index], 1.0e-6f, "cunmqr_ multi-reflector entry");
        }
    }
}

int main(void) {
    srand(42);
    test_cunmqr_basic();
    print_test_summary("cunmqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
