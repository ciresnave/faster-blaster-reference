/* Test for cunmbr_. */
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

static void test_cunmbr_basic(void) {
    TEST_SUITE("cunmbr_ basic");
    TEST_CASE("rejects invalid trans");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'T';
        int m = 1;
        int n = 1;
        int k = 1;
        float _Complex a[1] = {1.0f};
        int lda = 1;
        float _Complex tau[1] = {0.0f};
        float _Complex c[1] = {1.0f};
        int ldc = 1;
        float _Complex work[1] = {0.0f};
        int lwork = 1;
        int info = 0;
        cunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "cunmbr_: invalid trans gives info=-3");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[4] = {0.0f};
        int lda = 2;
        float _Complex tau[1] = {0.0f};
        float _Complex c[4] = {0.0f};
        int ldc = 2;
        float _Complex work[1] = {0.0f};
        int lwork = -1;
        int info = 0;
        cunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmbr_: workspace query returns info=0");
        ASSERT_TRUE(crealf(work[0]) >= 1.0f, "cunmbr_: workspace query returns positive work size");
    }

    TEST_CASE("zero tau leaves matrix unchanged");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        int lda = 2;
        float _Complex tau[1] = {0.0f};
        float _Complex c[4] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I, 5.0f + 6.0f * _Complex_I,
                               7.0f + 8.0f * _Complex_I};
        int ldc = 2;
        float _Complex work_query[1] = {0.0f};
        int lwork = -1;
        int info = 0;
        cunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_query, &lwork, &info);
        lwork = (int)crealf(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        float _Complex work[2] = {0.0f, 0.0f};
        cunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmbr_: zero tau returns info=0");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0f, 1e-6f, "cunmbr_: C[0,0].real unchanged");
        ASSERT_EQ_FLT(cimagf(c[0]), 2.0f, 1e-6f, "cunmbr_: C[0,0].imag unchanged");
        ASSERT_EQ_FLT(crealf(c[3]), 7.0f, 1e-6f, "cunmbr_: C[1,1].real unchanged");
        ASSERT_EQ_FLT(cimagf(c[3]), 8.0f, 1e-6f, "cunmbr_: C[1,1].imag unchanged");
    }

    TEST_CASE("P from CGEBRD uses the reduced left-side LQ application path");
    {
        char vect = 'P';
        char side = 'L';
        char trans = 'N';
        char expected_trans = 'C';
        int n = 4;
        int nrhs = 2;
        int lda = 4;
        int ldc = 4;
        int info = 0;
        int mi = n - 1;
        int ni = nrhs;
        int reflector_count = n - 1;
        float _Complex a[16] = {
            4.0f + 0.0f * _Complex_I, 1.0f + 0.0f * _Complex_I, -2.0f + 0.0f * _Complex_I, 0.5f + 0.0f * _Complex_I,
            -1.0f + 0.0f * _Complex_I, 3.5f + 0.0f * _Complex_I, 0.75f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I,
            0.5f + 0.0f * _Complex_I, -1.5f + 0.0f * _Complex_I, 2.5f + 0.0f * _Complex_I, 1.25f + 0.0f * _Complex_I,
            2.0f + 0.0f * _Complex_I, 0.25f + 0.0f * _Complex_I, -0.5f + 0.0f * _Complex_I, 4.5f + 0.0f * _Complex_I,
        };
        float _Complex a_gebrd[16];
        float d[4];
        float e[3];
        float _Complex tauq[4];
        float _Complex taup[4];
        float _Complex gebrd_work[64];
        int gebrd_lwork = 64;
        float _Complex c_actual[8] = {
            1.0f + 0.5f * _Complex_I, -2.0f + 0.25f * _Complex_I, 0.5f - 0.75f * _Complex_I, 3.0f + 0.125f * _Complex_I,
            -1.5f + 0.375f * _Complex_I, 0.75f - 0.625f * _Complex_I, 2.25f + 0.25f * _Complex_I, -0.25f - 0.5f * _Complex_I,
        };
        float _Complex c_expected[8];
        float _Complex cunmbr_work[64];
        float _Complex cunmlq_work[64];
        int cunmbr_lwork = 64;
        int cunmlq_lwork = 64;

        memcpy(a_gebrd, a, sizeof(a));
        memcpy(c_expected, c_actual, sizeof(c_actual));

        cgebrd_(&n, &n, a_gebrd, &lda, d, e, tauq, taup, gebrd_work, &gebrd_lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmbr_: CGEBRD setup returns info=0");

        cunmbr_(&vect, &side, &trans, &n, &nrhs, &n, a_gebrd, &lda, taup, c_actual, &ldc, cunmbr_work, &cunmbr_lwork,
                &info);
        ASSERT_EQ_INT(info, 0, "cunmbr_: P reflector application returns info=0");

        cunmlq_(&side, &expected_trans, &mi, &ni, &reflector_count, a_gebrd + lda, &lda, taup, c_expected + 1, &ldc,
                cunmlq_work, &cunmlq_lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmbr_: expected reduced CUNMLQ path returns info=0");

        for (int index = 0; index < 8; ++index) {
            char message[96];

            snprintf(message, sizeof(message), "cunmbr_: CGEBRD P-path entry %d matches expected", index);
            assert_complex_close_f(c_actual[index], c_expected[index], 1.0e-4f, message);
        }
    }
}

int main(void) {
    srand(42);
    test_cunmbr_basic();
    print_test_summary("cunmbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
