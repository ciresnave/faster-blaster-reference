/* Test for cunmbr_. */
#include "../test_common.h"

extern void cunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);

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
}

int main(void) {
    srand(42);
    test_cunmbr_basic();
    print_test_summary("cunmbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
