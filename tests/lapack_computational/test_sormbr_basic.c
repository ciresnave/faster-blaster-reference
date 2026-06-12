/* Test for sormbr_ - apply bidiagonalization transformations (single) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>


static void test_sormbr_input_validation(void) {
    TEST_SUITE("sormbr_ input validation");
    TEST_CASE("invalid trans gives info=-3");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'X';
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 4;
        int info = 0;
        float a[1] = {1.0f};
        float tau[1] = {0.0f};
        float c[1] = {1.0f};
        float work[4];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "sormbr_: invalid trans gives info=-3");
    }
}

static void test_sormbr_workspace_query(void) {
    TEST_SUITE("sormbr_ workspace query");
    TEST_CASE("lwork=-1 returns info=0 and optimal work size");
    {
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 4;
        int n = 4;
        int k = 2;
        int lda = 4;
        int ldc = 4;
        int lwork = -1;
        int info = 0;
        float a[16] = {0.0f};
        float tau[2] = {0.0f, 0.0f};
        float c[16] = {0.0f};
        float work_q[1];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormbr_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "sormbr_: workspace query returns positive work size");
    }
}

static void test_sormbr_identity(void) {
    TEST_SUITE("sormbr_ identity transformation");
    TEST_CASE("Apply zero-tau Q to identity -> identity unchanged");
    {
        /* With tau[0]=0, the Householder reflection is identity -> C unchanged */
        char vect = 'Q';
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 2;
        int ldc = 2;
        int lwork = -1;
        int info = 0;
        float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float tau[1] = {0.0f};
        float c[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float work_q[1];
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        int opt = (int)work_q[0];
        if (opt < 1) {
            opt = 1;
        }
        float *work = (float *)malloc((size_t)opt * sizeof(float));
        sormbr_(&vect, &side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &opt, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sormbr_: identity transformation returns info=0");
        ASSERT_EQ_FLT(c[0], 1.0f, 1e-5f, "sormbr_: C[0,0] = 1.0 (unchanged)");
        ASSERT_EQ_FLT(c[1], 0.0f, 1e-5f, "sormbr_: C[1,0] = 0.0 (unchanged)");
        ASSERT_EQ_FLT(c[2], 0.0f, 1e-5f, "sormbr_: C[0,1] = 0.0 (unchanged)");
        ASSERT_EQ_FLT(c[3], 1.0f, 1e-5f, "sormbr_: C[1,1] = 1.0 (unchanged)");
    }
}

static void test_sormbr_p_left_no_trans_matches_gebrd_reflector_path(void) {
    TEST_SUITE("sormbr_ P reflector path");
    TEST_CASE("P from SGEBRD uses the reduced left-side LQ application path");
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
        float a[16] = {
            4.0f, 1.0f, -2.0f, 0.5f,
            -1.0f, 3.5f, 0.75f, 2.0f,
            0.5f, -1.5f, 2.5f, 1.25f,
            2.0f, 0.25f, -0.5f, 4.5f,
        };
        float a_gebrd[16];
        float d[4];
        float e[3];
        float tauq[4];
        float taup[4];
        float gebrd_work[64];
        int gebrd_lwork = 64;
        float c_actual[8] = {
            1.0f, -2.0f, 0.5f, 3.0f,
            -1.5f, 0.75f, 2.25f, -0.25f,
        };
        float c_expected[8];
        float sormbr_work[64];
        float sormlq_work[64];
        int sormbr_lwork = 64;
        int sormlq_lwork = 64;

        memcpy(a_gebrd, a, sizeof(a));
        memcpy(c_expected, c_actual, sizeof(c_actual));

        sgebrd_(&n, &n, a_gebrd, &lda, d, e, tauq, taup, gebrd_work, &gebrd_lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormbr_: SGEBRD setup returns info=0");

        sormbr_(&vect, &side, &trans, &n, &nrhs, &n, a_gebrd, &lda, taup, c_actual, &ldc, sormbr_work, &sormbr_lwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sormbr_: P reflector application returns info=0");

        sormlq_(&side, &expected_trans, &mi, &ni, &reflector_count, a_gebrd + lda, &lda, taup, c_expected + 1, &ldc,
                sormlq_work, &sormlq_lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormbr_: expected reduced SORMLQ path returns info=0");

        for (int index = 0; index < 8; ++index) {
            char message[96];
            snprintf(message, sizeof(message), "sormbr_: SGEBRD P-path entry %d matches expected", index);
            ASSERT_EQ_FLT(c_actual[index], c_expected[index], 1e-4f, message);
        }
    }
}

int main(void) {
    srand(42);
    test_sormbr_input_validation();
    test_sormbr_workspace_query();
    test_sormbr_identity();
    test_sormbr_p_left_no_trans_matches_gebrd_reflector_path();
    print_test_summary("sormbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
