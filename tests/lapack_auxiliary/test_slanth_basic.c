/* Tests for slanth_ */
#include "../test_common.h"

extern float slanth_(char *norm, int *n, float *a, int *lda, float *work);

static void test_slanth_basic(void) {
    TEST_SUITE("slanth_ basic");

    TEST_CASE("returns exact M O I F and E norms over the active Hessenberg band");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 3;
        int lda = 4;
        float a[12] = {
            1.0F, -2.0F, 99.0F, 77.0F, 3.0F, -4.0F, 5.0F, 78.0F, -6.0F, 7.0F, -8.0F, 79.0F,
        };
        float work[3] = {11.0F, 12.0F, 13.0F};
        float work_inf[3] = {0.0F, 0.0F, 0.0F};

        ASSERT_EQ_FLT(slanth_(&max_norm, &n, a, &lda, work), 8.0F, 1.0e-6F, "slanth active-band max norm");
        ASSERT_EQ_FLT(slanth_(&one_norm, &n, a, &lda, work), 21.0F, 1.0e-6F, "slanth one norm");
        ASSERT_EQ_FLT(slanth_(&inf_norm, &n, a, &lda, work_inf), 13.0F, 1.0e-6F, "slanth infinity norm");
        ASSERT_EQ_FLT(slanth_(&frob_norm, &n, a, &lda, work), sqrtf(204.0F), 1.0e-6F, "slanth Frobenius norm");
        ASSERT_EQ_FLT(slanth_(&frob_alias, &n, a, &lda, work), sqrtf(204.0F), 1.0e-6F, "slanth E norm alias");
        ASSERT_EQ_FLT(a[2], 99.0F, 0.0F, "slanth leaves ignored entry unchanged");
        ASSERT_EQ_FLT(a[3], 77.0F, 0.0F, "slanth leaves column padding unchanged");
        ASSERT_EQ_FLT(work[0], 11.0F, 0.0F, "slanth leaves work unchanged");
        ASSERT_EQ_FLT(work[2], 13.0F, 0.0F, "slanth leaves work tail unchanged");
    }

    TEST_CASE("zero size returns zero and leaves storage unchanged");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        float a[1] = {5.0F};
        float work[1] = {6.0F};

        ASSERT_EQ_FLT(slanth_(&norm, &n, a, &lda, work), 0.0F, 0.0F, "slanth zero size");
        ASSERT_EQ_FLT(a[0], 5.0F, 0.0F, "slanth keeps a[0]");
        ASSERT_EQ_FLT(work[0], 6.0F, 0.0F, "slanth keeps work[0]");
    }
}

int main(void) {
    test_slanth_basic();
    print_test_summary("slanth_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
