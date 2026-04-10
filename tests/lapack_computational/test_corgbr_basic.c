/* Test for cungbr_. */
#include "../test_common.h"

extern void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

static void test_corgbr_basic(void) {
    TEST_SUITE("cungbr_ basic");
    TEST_CASE("rejects invalid vect");
    {
        char vect = 'X';
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {0.0f};
        int lda = 2;
        float _Complex tau[1] = {0.0f};
        float _Complex work[1] = {0.0f};
        int lwork = 1;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cungbr_: invalid vect reports info=-1");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {0.0f};
        int lda = 2;
        float _Complex tau[1] = {0.0f};
        float _Complex work[1] = {0.0f};
        int lwork = -1;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungbr_: workspace query returns info=0");
        ASSERT_TRUE(crealf(work[0]) >= 1.0f, "cungbr_: workspace query returns positive work size");
    }

    TEST_CASE("generates identity for zero-reflector Q case");
    {
        char vect = 'Q';
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I, 5.0f + 6.0f * _Complex_I,
                               7.0f + 8.0f * _Complex_I};
        int lda = 2;
        float _Complex tau[1] = {0.0f};
        float _Complex work[2] = {0.0f, 0.0f};
        int lwork = 2;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungbr_: zero-reflector Q returns info=0");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0f, 1e-6f, "cungbr_: Q(1,1).real=1");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0f, 1e-6f, "cungbr_: Q(1,1).imag=0");
        ASSERT_EQ_FLT(crealf(a[3]), 1.0f, 1e-6f, "cungbr_: Q(2,2).real=1");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0f, 1e-6f, "cungbr_: Q(2,2).imag=0");
    }
}

int main(void) {
    srand(42);
    test_corgbr_basic();
    print_test_summary("cungbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
