/* Deterministic tests for stgevc_. */
#include "../test_common.h"

extern void stgevc_(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);

static void test_stgevc_basic(void) {
    TEST_SUITE("stgevc_ basic");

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
        float s[1] = {0.0F};
        float p[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[1] = {0.0F};

        stgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, &info);

        ASSERT_EQ_INT(info, 0, "stgevc_ accepts n=0");
        ASSERT_EQ_INT(m, 0, "stgevc_ sets m to zero on quick-return");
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
        float s[1] = {2.0F};
        float p[1] = {1.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[1] = {0.0F};

        stgevc_(&side, &howmny, select, &n, s, &lds, p, &ldp, vl, &ldvl, vr, &ldvr, &mm, &m, work, &info);

        ASSERT_EQ_INT(info, 0, "stgevc_ accepts 1x1 diagonal input");
        ASSERT_EQ_INT(m, 1, "stgevc_ reports one computed eigenvector");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0e-6F, "stgevc_ right eigenvector is normalized");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0e-6F, "stgevc_ left eigenvector is normalized");
    }
}

int main(void) {
    srand(42);
    test_stgevc_basic();
    print_test_summary("stgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
