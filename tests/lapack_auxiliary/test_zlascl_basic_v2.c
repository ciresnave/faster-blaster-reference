/* Focused subset and stride-layout tests for zlascl_ */
#include "../test_common.h"

extern void zlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double _Complex *a,
                    int *lda, int *info);

static double _Complex mkz_v2(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zlascl_basic_v2(void) {
    TEST_SUITE("zlascl_ basic v2");

    TEST_CASE("Subset general matrix with non-unit stride layout scales only active complex block");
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
        double _Complex a[8] = {mkz_v2(1.0, 1.0), mkz_v2(2.0, 2.0), mkz_v2(90.0, 900.0), mkz_v2(91.0, 910.0),
                                mkz_v2(3.0, 3.0), mkz_v2(4.0, 4.0), mkz_v2(92.0, 920.0), mkz_v2(93.0, 930.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlascl subset general info");
        ASSERT_EQ_DBL(__real__(a[0]), 3.0, 1.0e-12, "zlascl subset general a00 real");
        ASSERT_EQ_DBL(__imag__(a[0]), 3.0, 1.0e-12, "zlascl subset general a00 imag");
        ASSERT_EQ_DBL(__real__(a[5]), 12.0, 1.0e-12, "zlascl subset general a11 real");
        ASSERT_EQ_DBL(__imag__(a[5]), 12.0, 1.0e-12, "zlascl subset general a11 imag");
        ASSERT_EQ_DBL(__real__(a[2]), 90.0, 1.0e-12, "zlascl subset general guard real");
        ASSERT_EQ_DBL(__imag__(a[6]), 920.0, 1.0e-12, "zlascl subset general guard imag");
    }

    TEST_CASE("Subset upper triangular with non-unit stride layout preserves lower complex entries");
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
        double _Complex a[15] = {mkz_v2(1.0, 1.0),    mkz_v2(2.0, 2.0),    mkz_v2(90.0, 900.0), mkz_v2(91.0, 910.0),
                                 mkz_v2(92.0, 920.0), mkz_v2(3.0, 3.0),    mkz_v2(4.0, 4.0),    mkz_v2(5.0, 5.0),
                                 mkz_v2(93.0, 930.0), mkz_v2(94.0, 940.0), mkz_v2(6.0, 6.0),    mkz_v2(7.0, 7.0),
                                 mkz_v2(8.0, 8.0),    mkz_v2(95.0, 950.0), mkz_v2(96.0, 960.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlascl subset upper info");
        ASSERT_EQ_DBL(__real__(a[0]), 2.0, 1.0e-12, "zlascl subset upper a11 real");
        ASSERT_EQ_DBL(__real__(a[1]), 2.0, 1.0e-12, "zlascl subset upper lower10 real");
        ASSERT_EQ_DBL(__real__(a[5]), 6.0, 1.0e-12, "zlascl subset upper a12 real");
        ASSERT_EQ_DBL(__real__(a[6]), 8.0, 1.0e-12, "zlascl subset upper a22 real");
        ASSERT_EQ_DBL(__real__(a[7]), 5.0, 1.0e-12, "zlascl subset upper lower21 real");
        ASSERT_EQ_DBL(__imag__(a[12]), 16.0, 1.0e-12, "zlascl subset upper a33 imag");
        ASSERT_EQ_DBL(__imag__(a[13]), 950.0, 1.0e-12, "zlascl subset upper guard imag");
    }

    TEST_CASE("Subset lower band storage with non-unit stride layout scales only stored complex rows");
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
        double _Complex a[12] = {mkz_v2(1.0, 1.0),    mkz_v2(10.0, 10.0),  mkz_v2(90.0, 900.0), mkz_v2(2.0, 2.0),
                                 mkz_v2(20.0, 20.0),  mkz_v2(91.0, 910.0), mkz_v2(3.0, 3.0),    mkz_v2(30.0, 30.0),
                                 mkz_v2(92.0, 920.0), mkz_v2(4.0, 4.0),    mkz_v2(40.0, 40.0),  mkz_v2(93.0, 930.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlascl subset band info");
        ASSERT_EQ_DBL(__real__(a[0]), 3.0, 1.0e-12, "zlascl subset band col0 diag real");
        ASSERT_EQ_DBL(__imag__(a[1]), 30.0, 1.0e-12, "zlascl subset band col0 subdiag imag");
        ASSERT_EQ_DBL(__real__(a[2]), 90.0, 1.0e-12, "zlascl subset band guard real");
        ASSERT_EQ_DBL(__real__(a[6]), 9.0, 1.0e-12, "zlascl subset band col2 diag real");
        ASSERT_EQ_DBL(__imag__(a[7]), 90.0, 1.0e-12, "zlascl subset band col2 subdiag imag");
        ASSERT_EQ_DBL(__real__(a[10]), 40.0, 1.0e-12, "zlascl subset band trailing guard real");
    }

    TEST_CASE("Subset upper band stride layout scales only active rows in padded complex storage");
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
        double _Complex a[12] = {mkz_v2(90.0, 900.0), mkz_v2(1.0, 1.0),    mkz_v2(80.0, 800.0), mkz_v2(10.0, 10.0),
                                 mkz_v2(2.0, 2.0),    mkz_v2(81.0, 810.0), mkz_v2(20.0, 20.0),  mkz_v2(3.0, 3.0),
                                 mkz_v2(82.0, 820.0), mkz_v2(30.0, 30.0),  mkz_v2(4.0, 4.0),    mkz_v2(83.0, 830.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlascl subset q info");
        ASSERT_EQ_DBL(__real__(a[0]), 90.0, 1.0e-12, "zlascl subset q guard00 real");
        ASSERT_EQ_DBL(__imag__(a[1]), 2.0, 1.0e-12, "zlascl subset q col0 diag imag");
        ASSERT_EQ_DBL(__real__(a[3]), 20.0, 1.0e-12, "zlascl subset q col1 superdiag real");
        ASSERT_EQ_DBL(__imag__(a[4]), 4.0, 1.0e-12, "zlascl subset q col1 diag imag");
        ASSERT_EQ_DBL(__real__(a[8]), 82.0, 1.0e-12, "zlascl subset q guard2 real");
        ASSERT_EQ_DBL(__imag__(a[9]), 60.0, 1.0e-12, "zlascl subset q col3 superdiag imag");
        ASSERT_EQ_DBL(__real__(a[10]), 8.0, 1.0e-12, "zlascl subset q col3 diag real");
    }
}

int main(void) {
    srand(42);
    test_zlascl_basic_v2();
    print_test_summary("zlascl_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
