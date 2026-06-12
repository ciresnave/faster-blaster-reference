/* Focused subset and stride-layout tests for dlascl_ */
#include "../test_common.h"

extern void dlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a, int *lda,
                    int *info);

static void test_dlascl_basic_v2(void) {
    TEST_SUITE("dlascl_ basic v2");

    TEST_CASE("Subset general matrix with non-unit stride layout scales only active block");
    {
        char type = 'g';
        int kl = 0;
        int ku = 0;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 2;
        int n = 2;
        int lda = 4;
        int info = -1;
        double a[8] = {1.0, 2.0, 90.0, 91.0, 3.0, 4.0, 92.0, 93.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "dlascl subset general info");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "dlascl subset general a00");
        ASSERT_EQ_DBL(a[1], 6.0, 1.0e-12, "dlascl subset general a10");
        ASSERT_EQ_DBL(a[4], 9.0, 1.0e-12, "dlascl subset general a01");
        ASSERT_EQ_DBL(a[5], 12.0, 1.0e-12, "dlascl subset general a11");
        ASSERT_EQ_DBL(a[2], 90.0, 1.0e-12, "dlascl subset general guard0");
        ASSERT_EQ_DBL(a[6], 92.0, 1.0e-12, "dlascl subset general guard1");
    }

    TEST_CASE("Subset upper triangular with non-unit stride layout preserves lower entries");
    {
        char type = 'U';
        int kl = 0;
        int ku = 0;
        double cfrom = 1.0;
        double cto = 2.0;
        int m = 3;
        int n = 3;
        int lda = 5;
        int info = -1;
        double a[15] = {1.0, 2.0, 90.0, 91.0, 92.0, 3.0, 4.0, 5.0, 93.0, 94.0, 6.0, 7.0, 8.0, 95.0, 96.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "dlascl subset upper info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "dlascl subset upper a11");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0e-12, "dlascl subset upper lower10");
        ASSERT_EQ_DBL(a[5], 6.0, 1.0e-12, "dlascl subset upper a12");
        ASSERT_EQ_DBL(a[6], 8.0, 1.0e-12, "dlascl subset upper a22");
        ASSERT_EQ_DBL(a[7], 5.0, 1.0e-12, "dlascl subset upper lower21");
        ASSERT_EQ_DBL(a[10], 12.0, 1.0e-12, "dlascl subset upper a13");
        ASSERT_EQ_DBL(a[12], 16.0, 1.0e-12, "dlascl subset upper a33");
        ASSERT_EQ_DBL(a[13], 95.0, 1.0e-12, "dlascl subset upper guard");
    }

    TEST_CASE("Subset lower band storage with non-unit stride layout scales only stored rows");
    {
        char type = 'B';
        int kl = 1;
        int ku = 1;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 4;
        int n = 4;
        int lda = 3;
        int info = -1;
        double a[12] = {1.0, 10.0, 90.0, 2.0, 20.0, 91.0, 3.0, 30.0, 92.0, 4.0, 40.0, 93.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "dlascl subset band info");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "dlascl subset band col0 diag");
        ASSERT_EQ_DBL(a[1], 30.0, 1.0e-12, "dlascl subset band col0 subdiag");
        ASSERT_EQ_DBL(a[2], 90.0, 1.0e-12, "dlascl subset band guard0");
        ASSERT_EQ_DBL(a[6], 9.0, 1.0e-12, "dlascl subset band col2 diag");
        ASSERT_EQ_DBL(a[7], 90.0, 1.0e-12, "dlascl subset band col2 subdiag");
        ASSERT_EQ_DBL(a[10], 40.0, 1.0e-12, "dlascl subset band trailing guard");
    }

    TEST_CASE("Subset upper band stride layout scales only active rows in padded storage");
    {
        char type = 'Q';
        int kl = 1;
        int ku = 1;
        double cfrom = 3.0;
        double cto = 6.0;
        int m = 4;
        int n = 4;
        int lda = 3;
        int info = -1;
        double a[12] = {90.0, 1.0, 80.0, 10.0, 2.0, 81.0, 20.0, 3.0, 82.0, 30.0, 4.0, 83.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "dlascl subset q info");
        ASSERT_EQ_DBL(a[0], 90.0, 1.0e-12, "dlascl subset q guard00");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0e-12, "dlascl subset q col0 diag");
        ASSERT_EQ_DBL(a[3], 20.0, 1.0e-12, "dlascl subset q col1 superdiag");
        ASSERT_EQ_DBL(a[4], 4.0, 1.0e-12, "dlascl subset q col1 diag");
        ASSERT_EQ_DBL(a[8], 82.0, 1.0e-12, "dlascl subset q guard2");
        ASSERT_EQ_DBL(a[9], 60.0, 1.0e-12, "dlascl subset q col3 superdiag");
        ASSERT_EQ_DBL(a[10], 8.0, 1.0e-12, "dlascl subset q col3 diag");
    }
}

int main(void) {
    srand(42);
    test_dlascl_basic_v2();
    print_test_summary("dlascl_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
