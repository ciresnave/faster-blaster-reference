/* Test for dorgbr_. */
#include "../test_common.h"

extern void dorgbr_(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work, const int *lwork, int *info);

static void test_dorgbr_basic(void) {
    TEST_SUITE("dorgbr_ basic");
    TEST_CASE("rejects invalid vect");
    {
        char vect = 'X';
        int m = 2;
        int n = 2;
        int k = 0;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dorgbr_: invalid vect reports info=-1");
    }

    TEST_CASE("rejects Q shape with m less than n");
    {
        char vect = 'Q';
        int m = 1;
        int n = 2;
        int k = 0;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dorgbr_: invalid Q shape reports info=-2");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'P';
        int m = 2;
        int n = 3;
        int k = 0;
        double a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgbr_: workspace query returns info=0");
        ASSERT_TRUE(work[0] >= 1.0, "dorgbr_: workspace query returns positive work size");
    }

    TEST_CASE("generates identity rows for zero-reflector P case");
    {
        char vect = 'P';
        int m = 2;
        int n = 3;
        int k = 0;
        double a[6] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgbr_: zero-reflector P returns info=0");
        ASSERT_EQ_DBL(a[0], 1.0, 1e-12, "dorgbr_: P(1,1)=1");
        ASSERT_EQ_DBL(a[1], 0.0, 1e-12, "dorgbr_: P(2,1)=0");
        ASSERT_EQ_DBL(a[2], 0.0, 1e-12, "dorgbr_: P(1,2)=0");
        ASSERT_EQ_DBL(a[3], 1.0, 1e-12, "dorgbr_: P(2,2)=1");
        ASSERT_EQ_DBL(a[4], 0.0, 1e-12, "dorgbr_: P(1,3)=0");
        ASSERT_EQ_DBL(a[5], 0.0, 1e-12, "dorgbr_: P(2,3)=0");
    }

    TEST_CASE("delegates P reflector generation for k equals 1");
    {
        char vect = 'P';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[4] = {1.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double tau[1] = {2.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgbr_: reflector-backed P returns info=0");
        ASSERT_EQ_DBL(a[0], -1.0, 1e-12, "dorgbr_: P(1,1)=-1");
        ASSERT_EQ_DBL(a[1], 0.0, 1e-12, "dorgbr_: P(2,1)=0");
        ASSERT_EQ_DBL(a[2], 0.0, 1e-12, "dorgbr_: P(1,2)=0");
        ASSERT_EQ_DBL(a[3], 1.0, 1e-12, "dorgbr_: P(2,2)=1");
    }
}

int main(void) {
    srand(42);
    test_dorgbr_basic();
    print_test_summary("dorgbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
