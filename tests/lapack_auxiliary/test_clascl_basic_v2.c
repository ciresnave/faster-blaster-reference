/* Focused subset and stride-layout tests for clascl_ */
#include "../test_common.h"

extern void clascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float _Complex *a, int *lda,
                    int *info);

static float _Complex mkc_v2(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_clascl_basic_v2(void) {
    TEST_SUITE("clascl_ basic v2");

    TEST_CASE("Subset general matrix with non-unit stride layout scales only active complex block");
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
        float _Complex a[8] = {mkc_v2(1.0F, 1.0F), mkc_v2(2.0F, 2.0F), mkc_v2(90.0F, 900.0F), mkc_v2(91.0F, 910.0F),
                               mkc_v2(3.0F, 3.0F), mkc_v2(4.0F, 4.0F), mkc_v2(92.0F, 920.0F), mkc_v2(93.0F, 930.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clascl subset general info");
        ASSERT_EQ_FLT(__real__(a[0]), 3.0F, 1.0e-6F, "clascl subset general a00 real");
        ASSERT_EQ_FLT(__imag__(a[0]), 3.0F, 1.0e-6F, "clascl subset general a00 imag");
        ASSERT_EQ_FLT(__real__(a[5]), 12.0F, 1.0e-6F, "clascl subset general a11 real");
        ASSERT_EQ_FLT(__imag__(a[5]), 12.0F, 1.0e-6F, "clascl subset general a11 imag");
        ASSERT_EQ_FLT(__real__(a[2]), 90.0F, 1.0e-6F, "clascl subset general guard real");
        ASSERT_EQ_FLT(__imag__(a[6]), 920.0F, 1.0e-5F, "clascl subset general guard imag");
    }

    TEST_CASE("Subset upper triangular with non-unit stride layout preserves lower complex entries");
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
        float _Complex a[15] = {mkc_v2(1.0F, 1.0F),    mkc_v2(2.0F, 2.0F),    mkc_v2(90.0F, 900.0F),
                                mkc_v2(91.0F, 910.0F), mkc_v2(92.0F, 920.0F), mkc_v2(3.0F, 3.0F),
                                mkc_v2(4.0F, 4.0F),    mkc_v2(5.0F, 5.0F),    mkc_v2(93.0F, 930.0F),
                                mkc_v2(94.0F, 940.0F), mkc_v2(6.0F, 6.0F),    mkc_v2(7.0F, 7.0F),
                                mkc_v2(8.0F, 8.0F),    mkc_v2(95.0F, 950.0F), mkc_v2(96.0F, 960.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clascl subset upper info");
        ASSERT_EQ_FLT(__real__(a[0]), 2.0F, 1.0e-6F, "clascl subset upper a11 real");
        ASSERT_EQ_FLT(__real__(a[1]), 2.0F, 1.0e-6F, "clascl subset upper lower10 real");
        ASSERT_EQ_FLT(__real__(a[5]), 6.0F, 1.0e-6F, "clascl subset upper a12 real");
        ASSERT_EQ_FLT(__real__(a[6]), 8.0F, 1.0e-6F, "clascl subset upper a22 real");
        ASSERT_EQ_FLT(__real__(a[7]), 5.0F, 1.0e-6F, "clascl subset upper lower21 real");
        ASSERT_EQ_FLT(__imag__(a[12]), 16.0F, 1.0e-6F, "clascl subset upper a33 imag");
        ASSERT_EQ_FLT(__imag__(a[13]), 950.0F, 1.0e-4F, "clascl subset upper guard imag");
    }

    TEST_CASE("Subset lower band storage with non-unit stride layout scales only stored complex rows");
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
        float _Complex a[12] = {mkc_v2(1.0F, 1.0F), mkc_v2(10.0F, 10.0F), mkc_v2(90.0F, 900.0F),
                                mkc_v2(2.0F, 2.0F), mkc_v2(20.0F, 20.0F), mkc_v2(91.0F, 910.0F),
                                mkc_v2(3.0F, 3.0F), mkc_v2(30.0F, 30.0F), mkc_v2(92.0F, 920.0F),
                                mkc_v2(4.0F, 4.0F), mkc_v2(40.0F, 40.0F), mkc_v2(93.0F, 930.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clascl subset band info");
        ASSERT_EQ_FLT(__real__(a[0]), 3.0F, 1.0e-6F, "clascl subset band col0 diag real");
        ASSERT_EQ_FLT(__imag__(a[1]), 30.0F, 1.0e-6F, "clascl subset band col0 subdiag imag");
        ASSERT_EQ_FLT(__real__(a[2]), 90.0F, 1.0e-6F, "clascl subset band guard real");
        ASSERT_EQ_FLT(__real__(a[6]), 9.0F, 1.0e-6F, "clascl subset band col2 diag real");
        ASSERT_EQ_FLT(__imag__(a[7]), 90.0F, 1.0e-6F, "clascl subset band col2 subdiag imag");
        ASSERT_EQ_FLT(__real__(a[10]), 40.0F, 1.0e-6F, "clascl subset band trailing guard real");
    }

    TEST_CASE("Subset upper band stride layout scales only active rows in padded complex storage");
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
        float _Complex a[12] = {mkc_v2(90.0F, 900.0F), mkc_v2(1.0F, 1.0F), mkc_v2(80.0F, 800.0F),
                                mkc_v2(10.0F, 10.0F),  mkc_v2(2.0F, 2.0F), mkc_v2(81.0F, 810.0F),
                                mkc_v2(20.0F, 20.0F),  mkc_v2(3.0F, 3.0F), mkc_v2(82.0F, 820.0F),
                                mkc_v2(30.0F, 30.0F),  mkc_v2(4.0F, 4.0F), mkc_v2(83.0F, 830.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clascl subset q info");
        ASSERT_EQ_FLT(__real__(a[0]), 90.0F, 1.0e-6F, "clascl subset q guard00 real");
        ASSERT_EQ_FLT(__imag__(a[1]), 2.0F, 1.0e-6F, "clascl subset q col0 diag imag");
        ASSERT_EQ_FLT(__real__(a[3]), 20.0F, 1.0e-6F, "clascl subset q col1 superdiag real");
        ASSERT_EQ_FLT(__imag__(a[4]), 4.0F, 1.0e-6F, "clascl subset q col1 diag imag");
        ASSERT_EQ_FLT(__real__(a[8]), 82.0F, 1.0e-6F, "clascl subset q guard2 real");
        ASSERT_EQ_FLT(__imag__(a[9]), 60.0F, 1.0e-6F, "clascl subset q col3 superdiag imag");
        ASSERT_EQ_FLT(__real__(a[10]), 8.0F, 1.0e-6F, "clascl subset q col3 diag real");
    }
}

int main(void) {
    srand(42);
    test_clascl_basic_v2();
    print_test_summary("clascl_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
