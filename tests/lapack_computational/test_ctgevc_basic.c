/* Deterministic tests for ctgevc_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ctgevc_basic(void) {
    TEST_SUITE("ctgevc_ basic");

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
        float _Complex s[1] = {0.0F};
        float _Complex p[1] = {0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        ctgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "ctgevc_ accepts n=0");
        ASSERT_EQ_INT(m, 0, "ctgevc_ sets m to zero on quick-return");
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
        float _Complex s[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex p[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex vl[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex vr[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};

        ctgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "ctgevc_ accepts 1x1 diagonal input");
        ASSERT_EQ_INT(m, 1, "ctgevc_ reports one computed eigenvector");
        ASSERT_EQ_FLT(crealf(vr[0]), 1.0F, 1.0e-6F, "ctgevc_ right eigenvector is normalized");
        ASSERT_EQ_FLT(cimagf(vr[0]), 0.0F, 1.0e-6F, "ctgevc_ right eigenvector stays real for real diagonal pair");
        ASSERT_EQ_FLT(crealf(vl[0]), 1.0F, 1.0e-6F, "ctgevc_ left eigenvector is normalized");
        ASSERT_EQ_FLT(cimagf(vl[0]), 0.0F, 1.0e-6F, "ctgevc_ left eigenvector stays real for real diagonal pair");
    }
}

int main(void) {
    srand(42);
    test_ctgevc_basic();
    print_test_summary("ctgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
