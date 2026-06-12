/* Test for dormbr_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

static void test_dormbr_basic(void) {
    TEST_SUITE("dormbr_ basic");
    TEST_CASE("rejects invalid trans");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'X';
        int m = 1;
        int n = 1;
        int k = 1;
        double a[1] = {1.0};
        int lda = 1;
        double tau[1] = {0.0};
        double c[1] = {1.0};
        int ldc = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "dormbr_: invalid trans gives info=-3");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int k = 1;
        double a[9] = {0.0};
        int lda = 3;
        double tau[1] = {0.0};
        double c[6] = {0.0};
        int ldc = 3;
        double work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: workspace query returns info=0");
        ASSERT_TRUE(work[0] >= 1.0, "dormbr_: workspace query returns positive work size");
    }

    TEST_CASE("zero tau leaves matrix unchanged");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[4] = {1.0, 0.0, 0.0, 1.0};
        int lda = 2;
        double tau[1] = {0.0};
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        int ldc = 2;
        double work_query[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_query, &lwork, &info);
        lwork = (int)work_query[0];
        if (lwork < 1) {
            lwork = 1;
        }
        double work[2] = {0.0, 0.0};
        dormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: zero tau returns info=0");
        ASSERT_EQ_DBL(c[0], 1.0, 1e-12, "dormbr_: C[0,0] unchanged");
        ASSERT_EQ_DBL(c[1], 2.0, 1e-12, "dormbr_: C[1,0] unchanged");
        ASSERT_EQ_DBL(c[2], 3.0, 1e-12, "dormbr_: C[0,1] unchanged");
        ASSERT_EQ_DBL(c[3], 4.0, 1e-12, "dormbr_: C[1,1] unchanged");
    }

    TEST_CASE("P from DGEBRD uses the reduced left-side LQ application path");
    {
        char vect = 'P';
        char side = 'L';
        char trans = 'N';
        char expected_trans = 'T';
        int n = 4;
        int nrhs = 2;
        int lda = 4;
        int ldc = 4;
        int info = 0;
        int mi = n - 1;
        int ni = nrhs;
        int reflector_count = n - 1;
        double a[16] = {
            4.0, 1.0, -2.0, 0.5,
            -1.0, 3.5, 0.75, 2.0,
            0.5, -1.5, 2.5, 1.25,
            2.0, 0.25, -0.5, 4.5,
        };
        double a_gebrd[16];
        double d[4];
        double e[3];
        double tauq[4];
        double taup[4];
        double gebrd_work[64];
        int gebrd_lwork = 64;
        double c_actual[8] = {
            1.0, -2.0, 0.5, 3.0,
            -1.5, 0.75, 2.25, -0.25,
        };
        double c_expected[8];
        double dormbr_work[64];
        double dormlq_work[64];
        int dormbr_lwork = 64;
        int dormlq_lwork = 64;

        memcpy(a_gebrd, a, sizeof(a));
        memcpy(c_expected, c_actual, sizeof(c_actual));

        dgebrd_(&n, &n, a_gebrd, &lda, d, e, tauq, taup, gebrd_work, &gebrd_lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: DGEBRD setup returns info=0");

        dormbr_(&vect, &side, &trans, &n, &nrhs, &n, a_gebrd, &lda, taup, c_actual, &ldc, dormbr_work, &dormbr_lwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: P reflector application returns info=0");

        dormlq_(&side, &expected_trans, &mi, &ni, &reflector_count, a_gebrd + lda, &lda, taup, c_expected + 1, &ldc,
                dormlq_work, &dormlq_lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormbr_: expected reduced DORMLQ path returns info=0");

        for (int index = 0; index < 8; ++index) {
            char message[96];
            snprintf(message, sizeof(message), "dormbr_: DGEBRD P-path entry %d matches expected", index);
            ASSERT_EQ_DBL(c_actual[index], c_expected[index], 1e-12, message);
        }
    }
}

int main(void) {
    srand(42);
    test_dormbr_basic();
    print_test_summary("dormbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
