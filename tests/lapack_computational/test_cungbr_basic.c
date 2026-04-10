/* Test for cungbr_. */
#include "../test_common.h"

extern void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

static void test_cungbr_basic(void) {
    TEST_SUITE("cungbr_ basic");

    TEST_CASE("rejects invalid vect");
    {
        char vect = 'X';
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {0.0F};
        int lda = 2;
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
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
        float _Complex a[4] = {0.0F};
        int lda = 2;
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        int lwork = -1;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungbr_: workspace query returns info=0");
        ASSERT_TRUE(__real__ work[0] >= 1.0F, "cungbr_: workspace query returns positive work size");
    }

    TEST_CASE("generates identity for zero-reflector Q case");
    {
        char vect = 'Q';
        int m = 2;
        int n = 2;
        int k = 0;
        float _Complex a[4] = {(1.0F + 2.0F * _Complex_I), (3.0F + 4.0F * _Complex_I), (5.0F + 6.0F * _Complex_I),
                               (7.0F + 8.0F * _Complex_I)};
        int lda = 2;
        float _Complex tau[1] = {0.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungbr_: zero-reflector Q returns info=0");
        ASSERT_EQ_FLT(__real__ a[0], 1.0F, 1e-6F, "cungbr_: Q(1,1).real=1");
        ASSERT_EQ_FLT(__imag__ a[0], 0.0F, 1e-6F, "cungbr_: Q(1,1).imag=0");
        ASSERT_EQ_FLT(__real__ a[3], 1.0F, 1e-6F, "cungbr_: Q(2,2).real=1");
        ASSERT_EQ_FLT(__imag__ a[3], 0.0F, 1e-6F, "cungbr_: Q(2,2).imag=0");
    }

    TEST_CASE("delegates P reflector generation for k equals 1");
    {
        char vect = 'P';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[4] = {(1.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I),
                               (0.0F + 0.0F * _Complex_I)};
        int lda = 2;
        float _Complex tau[1] = {(2.0F + 0.0F * _Complex_I)};
        float _Complex work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = 0;
        cungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cungbr_: reflector-backed P returns info=0");
        ASSERT_EQ_FLT(__real__ a[0], -1.0F, 1e-6F, "cungbr_: P(1,1).real=-1");
        ASSERT_EQ_FLT(__imag__ a[0], 0.0F, 1e-6F, "cungbr_: P(1,1).imag=0");
        ASSERT_EQ_FLT(__real__ a[1], 0.0F, 1e-6F, "cungbr_: P(2,1).real=0");
        ASSERT_EQ_FLT(__imag__ a[1], 0.0F, 1e-6F, "cungbr_: P(2,1).imag=0");
        ASSERT_EQ_FLT(__real__ a[2], 0.0F, 1e-6F, "cungbr_: P(1,2).real=0");
        ASSERT_EQ_FLT(__imag__ a[2], 0.0F, 1e-6F, "cungbr_: P(1,2).imag=0");
        ASSERT_EQ_FLT(__real__ a[3], 1.0F, 1e-6F, "cungbr_: P(2,2).real=1");
        ASSERT_EQ_FLT(__imag__ a[3], 0.0F, 1e-6F, "cungbr_: P(2,2).imag=0");
    }
}

int main(void) {
    srand(42);
    test_cungbr_basic();
    print_test_summary("cungbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
