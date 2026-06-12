/* Test for zunmbr_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complex_close_d(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void test_zunmbr_basic(void) {
    TEST_SUITE("zunmbr_ basic");
    TEST_CASE("rejects invalid trans");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'T';
        int m = 1;
        int n = 1;
        int k = 1;
        double _Complex a[1] = {1.0};
        int lda = 1;
        double _Complex tau[1] = {0.0};
        double _Complex c[1] = {1.0};
        int ldc = 1;
        double _Complex work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "zunmbr_: invalid trans gives info=-3");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[4] = {0.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex c[4] = {0.0};
        int ldc = 2;
        double _Complex work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: workspace query returns info=0");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zunmbr_: workspace query returns positive work size");
    }

    TEST_CASE("zero tau leaves matrix unchanged");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[4] = {1.0, 0.0, 0.0, 1.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex c[4] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I, 5.0 + 6.0 * _Complex_I,
                                7.0 + 8.0 * _Complex_I};
        int ldc = 2;
        double _Complex work_query[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_query, &lwork, &info);
        lwork = (int)creal(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        double _Complex work[2] = {0.0, 0.0};
        zunmbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: zero tau returns info=0");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 1e-12, "zunmbr_: C[0,0].real unchanged");
        ASSERT_EQ_DBL(cimag(c[0]), 2.0, 1e-12, "zunmbr_: C[0,0].imag unchanged");
        ASSERT_EQ_DBL(creal(c[3]), 7.0, 1e-12, "zunmbr_: C[1,1].real unchanged");
        ASSERT_EQ_DBL(cimag(c[3]), 8.0, 1e-12, "zunmbr_: C[1,1].imag unchanged");
    }

    TEST_CASE("P from ZGEBRD uses the reduced left-side LQ application path");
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
        double _Complex a[16] = {
            4.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, -2.0 + 0.0 * _Complex_I, 0.5 + 0.0 * _Complex_I,
            -1.0 + 0.0 * _Complex_I, 3.5 + 0.0 * _Complex_I, 0.75 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
            0.5 + 0.0 * _Complex_I, -1.5 + 0.0 * _Complex_I, 2.5 + 0.0 * _Complex_I, 1.25 + 0.0 * _Complex_I,
            2.0 + 0.0 * _Complex_I, 0.25 + 0.0 * _Complex_I, -0.5 + 0.0 * _Complex_I, 4.5 + 0.0 * _Complex_I,
        };
        double _Complex a_gebrd[16];
        double d[4];
        double e[3];
        double _Complex tauq[4];
        double _Complex taup[4];
        double _Complex gebrd_work[64];
        int gebrd_lwork = 64;
        double _Complex c_actual[8] = {
            1.0 + 0.5 * _Complex_I, -2.0 + 0.25 * _Complex_I, 0.5 - 0.75 * _Complex_I, 3.0 + 0.125 * _Complex_I,
            -1.5 + 0.375 * _Complex_I, 0.75 - 0.625 * _Complex_I, 2.25 + 0.25 * _Complex_I, -0.25 - 0.5 * _Complex_I,
        };
        double _Complex c_expected[8];
        double _Complex zunmbr_work[64];
        double _Complex zunmlq_work[64];
        int zunmbr_lwork = 64;
        int zunmlq_lwork = 64;

        memcpy(a_gebrd, a, sizeof(a));
        memcpy(c_expected, c_actual, sizeof(c_actual));

        zgebrd_(&n, &n, a_gebrd, &lda, d, e, tauq, taup, gebrd_work, &gebrd_lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: ZGEBRD setup returns info=0");

        zunmbr_(&vect, &side, &trans, &n, &nrhs, &n, a_gebrd, &lda, taup, c_actual, &ldc, zunmbr_work, &zunmbr_lwork,
                &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: P reflector application returns info=0");

        zunmlq_(&side, &expected_trans, &mi, &ni, &reflector_count, a_gebrd + lda, &lda, taup, c_expected + 1, &ldc,
                zunmlq_work, &zunmlq_lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmbr_: expected reduced ZUNMLQ path returns info=0");

        for (int index = 0; index < 8; ++index) {
            char message[96];

            snprintf(message, sizeof(message), "zunmbr_: ZGEBRD P-path entry %d matches expected", index);
            assert_complex_close_d(c_actual[index], c_expected[index], 1.0e-12, message);
        }
    }
}

int main(void) {
    srand(42);
    test_zunmbr_basic();
    print_test_summary("zunmbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
