/* Tests for slarfb_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float *v, int *ldv,
                    float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);

static void test_slarfb_basic(void) {
    TEST_SUITE("slarfb_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 0;
        int n = 0;
        int k = 0;
        int ldv = 1;
        int ldt = 1;
        int ldc = 1;
        int ldwork = 1;
        float v[1] = {0.0F};
        float t[1] = {0.0F};
        float c[1] = {0.0F};
        float work[1] = {0.0F};

        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        ASSERT_TRUE(1, "slarfb_ quick return");
    }

    TEST_CASE("Apply left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float v[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float t[4] = {1.0F, 0.0F, 0.0F, 0.5F};
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarfb left c00");
        ASSERT_EQ_FLT(c[1], 1.0F, 1.0e-6F, "slarfb left c10");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-6F, "slarfb left c01");
        ASSERT_EQ_FLT(c[3], 2.0F, 1.0e-6F, "slarfb left c11");
    }

    TEST_CASE("Apply right block reflector and zero T");
    {
        char side = 'R';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float v[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float t[4] = {1.0F, 0.0F, 0.0F, 0.5F};
        float zero_t[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float unchanged[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, zero_t, &ldt, unchanged, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarfb right c00");
        ASSERT_EQ_FLT(c[1], 0.0F, 1.0e-6F, "slarfb right c10");
        ASSERT_EQ_FLT(c[2], 1.5F, 1.0e-6F, "slarfb right c01");
        ASSERT_EQ_FLT(c[3], 2.0F, 1.0e-6F, "slarfb right c11");
        ASSERT_EQ_FLT(unchanged[0], 5.0F, 1.0e-6F, "slarfb zero T c00");
        ASSERT_EQ_FLT(unchanged[1], 6.0F, 1.0e-6F, "slarfb zero T c10");
        ASSERT_EQ_FLT(unchanged[2], 7.0F, 1.0e-6F, "slarfb zero T c01");
        ASSERT_EQ_FLT(unchanged[3], 8.0F, 1.0e-6F, "slarfb zero T c11");
    }
}

int main(void) {
    srand(42);
    test_slarfb_basic();
    print_test_summary("slarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
