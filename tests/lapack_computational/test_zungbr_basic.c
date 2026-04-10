/* Test for zungbr_. */
#include "../test_common.h"

extern void zungbr_(char *vect, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static void test_zungbr_basic(void) {
    TEST_SUITE("zungbr_ basic");

    TEST_CASE("rejects invalid vect");
    {
        char vect = 'X';
        int m = 2;
        int n = 2;
        int k = 0;
        double _Complex a[4] = {0.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        zungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zungbr_: invalid vect reports info=-1");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char vect = 'P';
        int m = 2;
        int n = 3;
        int k = 0;
        double _Complex a[6] = {0.0};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungbr_: workspace query returns info=0");
        ASSERT_TRUE(__real__ work[0] >= 1.0, "zungbr_: workspace query returns positive work size");
    }

    TEST_CASE("generates identity rows for zero-reflector P case");
    {
        char vect = 'P';
        int m = 2;
        int n = 3;
        int k = 0;
        double _Complex a[6] = {(1.0 + 1.0 * _Complex_I), (2.0 + 2.0 * _Complex_I), (3.0 + 3.0 * _Complex_I),
                                (4.0 + 4.0 * _Complex_I), (5.0 + 5.0 * _Complex_I), (6.0 + 6.0 * _Complex_I)};
        int lda = 2;
        double _Complex tau[1] = {0.0};
        double _Complex work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = 0;
        zungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungbr_: zero-reflector P returns info=0");
        ASSERT_EQ_DBL(__real__ a[0], 1.0, 1e-12, "zungbr_: P(1,1).real=1");
        ASSERT_EQ_DBL(__imag__ a[0], 0.0, 1e-12, "zungbr_: P(1,1).imag=0");
        ASSERT_EQ_DBL(__real__ a[3], 1.0, 1e-12, "zungbr_: P(2,2).real=1");
        ASSERT_EQ_DBL(__imag__ a[3], 0.0, 1e-12, "zungbr_: P(2,2).imag=0");
        ASSERT_EQ_DBL(__real__ a[4], 0.0, 1e-12, "zungbr_: P(1,3).real=0");
        ASSERT_EQ_DBL(__imag__ a[4], 0.0, 1e-12, "zungbr_: P(1,3).imag=0");
    }

    TEST_CASE("delegates P reflector generation for k equals 1");
    {
        char vect = 'P';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[4] = {(1.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I),
                                (0.0 + 0.0 * _Complex_I)};
        int lda = 2;
        double _Complex tau[1] = {(2.0 + 0.0 * _Complex_I)};
        double _Complex work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = 0;
        zungbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zungbr_: reflector-backed P returns info=0");
        ASSERT_EQ_DBL(__real__ a[0], -1.0, 1e-12, "zungbr_: P(1,1).real=-1");
        ASSERT_EQ_DBL(__imag__ a[0], 0.0, 1e-12, "zungbr_: P(1,1).imag=0");
        ASSERT_EQ_DBL(__real__ a[1], 0.0, 1e-12, "zungbr_: P(2,1).real=0");
        ASSERT_EQ_DBL(__imag__ a[1], 0.0, 1e-12, "zungbr_: P(2,1).imag=0");
        ASSERT_EQ_DBL(__real__ a[2], 0.0, 1e-12, "zungbr_: P(1,2).real=0");
        ASSERT_EQ_DBL(__imag__ a[2], 0.0, 1e-12, "zungbr_: P(1,2).imag=0");
        ASSERT_EQ_DBL(__real__ a[3], 1.0, 1e-12, "zungbr_: P(2,2).real=1");
        ASSERT_EQ_DBL(__imag__ a[3], 0.0, 1e-12, "zungbr_: P(2,2).imag=0");
    }
}

int main(void) {
    srand(42);
    test_zungbr_basic();
    print_test_summary("zungbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
