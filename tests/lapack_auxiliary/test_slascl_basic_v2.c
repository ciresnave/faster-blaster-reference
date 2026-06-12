/* Focused subset and stride-layout tests for slascl_ */
#include "../test_common.h"

extern void slascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a, int *lda,
                    int *info);

static void test_slascl_basic_v2(void) {
    TEST_SUITE("slascl_ basic v2");

    TEST_CASE("Subset general matrix with non-unit stride layout scales only active block");
    {
        char type = 'g';
        int kl = 0;
        int ku = 0;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 2;
        int n = 2;
        int lda = 4;
        int info = -1;
        float a[8] = {1.0F, 2.0F, 90.0F, 91.0F, 3.0F, 4.0F, 92.0F, 93.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "slascl subset general info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "slascl subset general a00");
        ASSERT_EQ_FLT(a[1], 6.0F, 1.0e-6F, "slascl subset general a10");
        ASSERT_EQ_FLT(a[4], 9.0F, 1.0e-6F, "slascl subset general a01");
        ASSERT_EQ_FLT(a[5], 12.0F, 1.0e-6F, "slascl subset general a11");
        ASSERT_EQ_FLT(a[2], 90.0F, 1.0e-6F, "slascl subset general guard0");
        ASSERT_EQ_FLT(a[6], 92.0F, 1.0e-6F, "slascl subset general guard1");
    }

    TEST_CASE("Subset upper triangular with non-unit stride layout preserves lower entries");
    {
        char type = 'U';
        int kl = 0;
        int ku = 0;
        float cfrom = 1.0F;
        float cto = 2.0F;
        int m = 3;
        int n = 3;
        int lda = 5;
        int info = -1;
        float a[15] = {1.0F, 2.0F, 90.0F, 91.0F, 92.0F, 3.0F, 4.0F, 5.0F, 93.0F, 94.0F, 6.0F, 7.0F, 8.0F, 95.0F, 96.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "slascl subset upper info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-6F, "slascl subset upper a11");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0e-6F, "slascl subset upper lower10");
        ASSERT_EQ_FLT(a[5], 6.0F, 1.0e-6F, "slascl subset upper a12");
        ASSERT_EQ_FLT(a[6], 8.0F, 1.0e-6F, "slascl subset upper a22");
        ASSERT_EQ_FLT(a[7], 5.0F, 1.0e-6F, "slascl subset upper lower21");
        ASSERT_EQ_FLT(a[10], 12.0F, 1.0e-6F, "slascl subset upper a13");
        ASSERT_EQ_FLT(a[12], 16.0F, 1.0e-6F, "slascl subset upper a33");
        ASSERT_EQ_FLT(a[13], 95.0F, 1.0e-6F, "slascl subset upper guard");
    }

    TEST_CASE("Subset lower band storage with non-unit stride layout scales only stored rows");
    {
        char type = 'B';
        int kl = 1;
        int ku = 1;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 4;
        int n = 4;
        int lda = 3;
        int info = -1;
        float a[12] = {1.0F, 10.0F, 90.0F, 2.0F, 20.0F, 91.0F, 3.0F, 30.0F, 92.0F, 4.0F, 40.0F, 93.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "slascl subset band info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "slascl subset band col0 diag");
        ASSERT_EQ_FLT(a[1], 30.0F, 1.0e-6F, "slascl subset band col0 subdiag");
        ASSERT_EQ_FLT(a[2], 90.0F, 1.0e-6F, "slascl subset band guard0");
        ASSERT_EQ_FLT(a[6], 9.0F, 1.0e-6F, "slascl subset band col2 diag");
        ASSERT_EQ_FLT(a[7], 90.0F, 1.0e-6F, "slascl subset band col2 subdiag");
        ASSERT_EQ_FLT(a[10], 40.0F, 1.0e-6F, "slascl subset band trailing guard");
    }

    TEST_CASE("Subset upper band stride layout scales only active rows in padded storage");
    {
        char type = 'Q';
        int kl = 1;
        int ku = 1;
        float cfrom = 3.0F;
        float cto = 6.0F;
        int m = 4;
        int n = 4;
        int lda = 3;
        int info = -1;
        float a[12] = {90.0F, 1.0F, 80.0F, 10.0F, 2.0F, 81.0F, 20.0F, 3.0F, 82.0F, 30.0F, 4.0F, 83.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "slascl subset q info");
        ASSERT_EQ_FLT(a[0], 90.0F, 1.0e-6F, "slascl subset q guard00");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0e-6F, "slascl subset q col0 diag");
        ASSERT_EQ_FLT(a[3], 20.0F, 1.0e-6F, "slascl subset q col1 superdiag");
        ASSERT_EQ_FLT(a[4], 4.0F, 1.0e-6F, "slascl subset q col1 diag");
        ASSERT_EQ_FLT(a[8], 82.0F, 1.0e-6F, "slascl subset q guard2");
        ASSERT_EQ_FLT(a[9], 60.0F, 1.0e-6F, "slascl subset q col3 superdiag");
        ASSERT_EQ_FLT(a[10], 8.0F, 1.0e-6F, "slascl subset q col3 diag");
    }
}

int main(void) {
    srand(42);
    test_slascl_basic_v2();
    print_test_summary("slascl_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
