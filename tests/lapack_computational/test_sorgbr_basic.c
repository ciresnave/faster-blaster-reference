/* Test for sorgbr_. */
#include "../test_common.h"

extern void sorgbr_(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work, const int *lwork, int *info);

static void test_sorgbr_basic(void) {
    TEST_SUITE("sorgbr_ basic");
    TEST_CASE("rejects invalid vect");
    {
        char vect = 'X';
        int m = 2;
        int n = 2;
        int k = 0;
        float a[4] = {0.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sorgbr_: invalid vect reports info=-1");
    }

    TEST_CASE("rejects Q shape with m less than n");
    {
        char vect = 'Q';
        int m = 1;
        int n = 2;
        int k = 0;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sorgbr_: invalid Q shape reports info=-2");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'Q';
        int m = 3;
        int n = 2;
        int k = 0;
        float a[6] = {0.0F};
        int lda = 3;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = -1;
        int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgbr_: workspace query returns info=0");
        ASSERT_TRUE(work[0] >= 1.0F, "sorgbr_: workspace query returns positive work size");
    }

    TEST_CASE("generates identity for zero-reflector Q case");
    {
        char vect = 'Q';
        int m = 2;
        int n = 2;
        int k = 0;
        float a[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgbr_: zero-reflector Q returns info=0");
        ASSERT_EQ_FLT(a[0], 1.0F, 1e-6F, "sorgbr_: Q(1,1)=1");
        ASSERT_EQ_FLT(a[1], 0.0F, 1e-6F, "sorgbr_: Q(2,1)=0");
        ASSERT_EQ_FLT(a[2], 0.0F, 1e-6F, "sorgbr_: Q(1,2)=0");
        ASSERT_EQ_FLT(a[3], 1.0F, 1e-6F, "sorgbr_: Q(2,2)=1");
    }

    TEST_CASE("delegates P reflector generation for k equals 1");
    {
        char vect = 'P';
        int m = 2;
        int n = 2;
        int k = 1;
        float a[4] = {1.0F, 0.0F, 0.0F, 0.0F};
        int lda = 2;
        float tau[1] = {2.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgbr_: reflector-backed P returns info=0");
        ASSERT_EQ_FLT(a[0], -1.0F, 1e-6F, "sorgbr_: P(1,1)=-1");
        ASSERT_EQ_FLT(a[1], 0.0F, 1e-6F, "sorgbr_: P(2,1)=0");
        ASSERT_EQ_FLT(a[2], 0.0F, 1e-6F, "sorgbr_: P(1,2)=0");
        ASSERT_EQ_FLT(a[3], 1.0F, 1e-6F, "sorgbr_: P(2,2)=1");
    }
}

int main(void) {
    srand(42);
    test_sorgbr_basic();
    print_test_summary("sorgbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
