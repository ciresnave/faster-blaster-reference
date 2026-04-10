/* Test for slarrc_ */
#include "../test_common.h"

extern void slarrc_(const char *jobt, const int *n, const float *vl, const float *vu, const float *d, const float *e,
                    const float *pivmin, int *isplit, int *m, int *tlmax, float *lam, int *iwork, int *info);

static void test_slarrc_basic(void) {
    TEST_SUITE("slarrc_ basic");
    TEST_CASE("Rejects invalid interval bounds");
    {
        char jobt = 'N';
        int n = 3;
        float vl = 3.0F;
        float vu = 1.0F;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e[3] = {0.0F, 0.0F, 0.0F};
        float pivmin = 1.0e-5F;
        int isplit = -1;
        int m = -1;
        int tlmax = -1;
        float lam[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(-4, info, "slarrc invalid bounds info");
    }
    TEST_CASE("Counts values in half-open interval");
    {
        char jobt = 'T';
        int n = 4;
        float vl = 1.5F;
        float vu = 4.5F;
        float d[4] = {1.0F, 2.0F, 4.0F, 5.0F};
        float e[4] = {0.3F, 0.2F, 0.1F, 0.0F};
        float pivmin = 1.0e-5F;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        float lam[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrc count info");
        ASSERT_EQ_INT(2, m, "slarrc count m");
        ASSERT_EQ_INT(2, tlmax, "slarrc tlmax");
        ASSERT_EQ_INT(2, isplit, "slarrc first included index");
        ASSERT_EQ_FLT(2.0F, lam[0], 0.0F, "slarrc lam[0]");
        ASSERT_EQ_FLT(4.0F, lam[1], 0.0F, "slarrc lam[1]");
        ASSERT_EQ_INT(2, iwork[0], "slarrc iwork[0]");
        ASSERT_EQ_INT(3, iwork[1], "slarrc iwork[1]");
    }
    TEST_CASE("Reports empty interval cleanly");
    {
        char jobt = 'N';
        int n = 3;
        float vl = 5.0F;
        float vu = 6.0F;
        float d[3] = {1.0F, 2.0F, 4.0F};
        float e[3] = {0.0F, 0.0F, 0.0F};
        float pivmin = 1.0e-5F;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        float lam[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrc empty info");
        ASSERT_EQ_INT(0, m, "slarrc empty m");
        ASSERT_EQ_INT(0, tlmax, "slarrc empty tlmax");
        ASSERT_EQ_INT(3, isplit, "slarrc empty isplit");
        ASSERT_EQ_FLT(5.5F, lam[0], 1.0e-6F, "slarrc empty midpoint");
        ASSERT_EQ_INT(0, iwork[0], "slarrc empty iwork[0]");
    }
}

int main(void) {
    srand(42);
    test_slarrc_basic();
    print_test_summary("slarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
