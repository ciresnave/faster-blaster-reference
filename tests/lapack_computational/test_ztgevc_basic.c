/* Deterministic tests for ztgevc_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ztgevc_basic(void) {
    TEST_SUITE("ztgevc_ basic");

    TEST_CASE("n=0 quick-return sets m to zero");
    {
        char side = 'R';
        char howmny = 'A';
        int select[1] = {1};
        int n = 0;
        int lds = 1;
        int ldp = 1;
        int ldvl = 1;
        int ldvr = 1;
        int mm = 0;
        int m = -1;
        int info = -1;
        double _Complex s[1] = {0.0};
        double _Complex p[1] = {0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        ztgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "ztgevc_ accepts n=0");
        ASSERT_EQ_INT(m, 0, "ztgevc_ sets m to zero on quick-return");
    }

    TEST_CASE("1x1 diagonal pair yields unit left and right eigenvectors");
    {
        char side = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = 1;
        int lds = 1;
        int ldp = 1;
        int ldvl = 1;
        int ldvr = 1;
        int mm = 1;
        int m = -1;
        int info = -1;
        double _Complex s[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex p[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex vl[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex vr[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};

        ztgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "ztgevc_ accepts 1x1 diagonal input");
        ASSERT_EQ_INT(m, 1, "ztgevc_ reports one computed eigenvector");
        ASSERT_EQ_DBL(creal(vr[0]), 1.0, 1.0e-12, "ztgevc_ right eigenvector is normalized");
        ASSERT_EQ_DBL(cimag(vr[0]), 0.0, 1.0e-12, "ztgevc_ right eigenvector stays real for real diagonal pair");
        ASSERT_EQ_DBL(creal(vl[0]), 1.0, 1.0e-12, "ztgevc_ left eigenvector is normalized");
        ASSERT_EQ_DBL(cimag(vl[0]), 0.0, 1.0e-12, "ztgevc_ left eigenvector stays real for real diagonal pair");
    }
}

int main(void) {
    srand(42);
    test_ztgevc_basic();
    print_test_summary("ztgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
