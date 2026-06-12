/* Tests for dlanth_ */
#include "../test_common.h"

extern double dlanth_(char *norm, int *n, double *a, int *lda, double *work);

static void test_dlanth_basic(void) {
    TEST_SUITE("dlanth_ basic");

    TEST_CASE("returns exact M O I F and E norms over the active Hessenberg band");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 3;
        int lda = 4;
        double a[12] = {
            1.0, -2.0, 99.0, 77.0, 3.0, -4.0, 5.0, 78.0, -6.0, 7.0, -8.0, 79.0,
        };
        double work[3] = {11.0, 12.0, 13.0};
        double work_inf[3] = {0.0, 0.0, 0.0};

        ASSERT_EQ_DBL(dlanth_(&max_norm, &n, a, &lda, work), 8.0, 1.0e-12, "dlanth active-band max norm");
        ASSERT_EQ_DBL(dlanth_(&one_norm, &n, a, &lda, work), 21.0, 1.0e-12, "dlanth one norm");
        ASSERT_EQ_DBL(dlanth_(&inf_norm, &n, a, &lda, work_inf), 13.0, 1.0e-12, "dlanth infinity norm");
        ASSERT_EQ_DBL(dlanth_(&frob_norm, &n, a, &lda, work), sqrt(204.0), 1.0e-12, "dlanth Frobenius norm");
        ASSERT_EQ_DBL(dlanth_(&frob_alias, &n, a, &lda, work), sqrt(204.0), 1.0e-12, "dlanth E norm alias");
        ASSERT_EQ_DBL(a[2], 99.0, 0.0, "dlanth leaves ignored entry unchanged");
        ASSERT_EQ_DBL(a[3], 77.0, 0.0, "dlanth leaves column padding unchanged");
        ASSERT_EQ_DBL(work[0], 11.0, 0.0, "dlanth leaves work unchanged");
        ASSERT_EQ_DBL(work[2], 13.0, 0.0, "dlanth leaves work tail unchanged");
    }

    TEST_CASE("zero size returns zero and leaves storage unchanged");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        double a[1] = {5.0};
        double work[1] = {6.0};

        ASSERT_EQ_DBL(dlanth_(&norm, &n, a, &lda, work), 0.0, 0.0, "dlanth zero size");
        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "dlanth keeps a[0]");
        ASSERT_EQ_DBL(work[0], 6.0, 0.0, "dlanth keeps work[0]");
    }
}

int main(void) {
    test_dlanth_basic();
    print_test_summary("dlanth_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
