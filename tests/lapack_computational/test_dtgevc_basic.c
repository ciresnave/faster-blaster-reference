/* Deterministic tests for dtgevc_. */
#include "../test_common.h"

extern void dtgevc_(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);

static void test_dtgevc_basic(void) {
    TEST_SUITE("dtgevc_ basic");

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
        double s[1] = {0.0};
        double p[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[1] = {0.0};

        dtgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, &info);

        ASSERT_EQ_INT(info, 0, "dtgevc_ accepts n=0");
        ASSERT_EQ_INT(m, 0, "dtgevc_ sets m to zero on quick-return");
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
        double s[1] = {2.0};
        double p[1] = {1.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[1] = {0.0};

        dtgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, &info);

        ASSERT_EQ_INT(info, 0, "dtgevc_ accepts 1x1 diagonal input");
        ASSERT_EQ_INT(m, 1, "dtgevc_ reports one computed eigenvector");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0e-12, "dtgevc_ right eigenvector is normalized");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0e-12, "dtgevc_ left eigenvector is normalized");
    }
}

int main(void) {
    srand(42);
    test_dtgevc_basic();
    print_test_summary("dtgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
