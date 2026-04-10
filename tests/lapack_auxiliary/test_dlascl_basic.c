/* Focused tests for dlascl_ */
#include "../test_common.h"

extern void dlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a, int *lda,
                    int *info);

static void test_dlascl_basic(void) {
    TEST_SUITE("dlascl_ basic");

    TEST_CASE("Lower triangular scales only lower entries");
    {
        char type = 'L';
        int kl = 0;
        int ku = 0;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = -1;
        double a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "lower info");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "lower a11");
        ASSERT_EQ_DBL(a[1], 6.0, 1.0e-12, "lower a21");
        ASSERT_EQ_DBL(a[2], 9.0, 1.0e-12, "lower a31");
        ASSERT_EQ_DBL(a[3], 4.0, 1.0e-12, "lower a12 untouched");
        ASSERT_EQ_DBL(a[4], 15.0, 1.0e-12, "lower a22");
        ASSERT_EQ_DBL(a[5], 18.0, 1.0e-12, "lower a32");
        ASSERT_EQ_DBL(a[6], 7.0, 1.0e-12, "lower a13 untouched");
        ASSERT_EQ_DBL(a[7], 8.0, 1.0e-12, "lower a23 untouched");
        ASSERT_EQ_DBL(a[8], 27.0, 1.0e-12, "lower a33");
    }

    TEST_CASE("Upper Hessenberg scales only entries on and above first subdiagonal");
    {
        char type = 'H';
        int kl = 0;
        int ku = 0;
        double cfrom = 1.0;
        double cto = 2.0;
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = -1;
        double a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "hessenberg info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "hessenberg a11");
        ASSERT_EQ_DBL(a[1], 4.0, 1.0e-12, "hessenberg a21");
        ASSERT_EQ_DBL(a[2], 3.0, 1.0e-12, "hessenberg a31 untouched");
        ASSERT_EQ_DBL(a[3], 8.0, 1.0e-12, "hessenberg a12");
        ASSERT_EQ_DBL(a[4], 10.0, 1.0e-12, "hessenberg a22");
        ASSERT_EQ_DBL(a[5], 12.0, 1.0e-12, "hessenberg a32");
        ASSERT_EQ_DBL(a[6], 14.0, 1.0e-12, "hessenberg a13");
        ASSERT_EQ_DBL(a[7], 16.0, 1.0e-12, "hessenberg a23");
        ASSERT_EQ_DBL(a[8], 18.0, 1.0e-12, "hessenberg a33");
    }

    TEST_CASE("Upper symmetric band storage scales only active band entries");
    {
        char type = 'Q';
        int kl = 1;
        int ku = 1;
        double cfrom = 3.0;
        double cto = 6.0;
        int m = 4;
        int n = 4;
        int lda = 2;
        int info = -1;
        double a[8] = {99.0, 1.0, 10.0, 2.0, 20.0, 3.0, 30.0, 4.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "upper band info");
        ASSERT_EQ_DBL(a[0], 99.0, 1.0e-12, "upper band unused entry untouched");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0e-12, "upper band col0 diag");
        ASSERT_EQ_DBL(a[2], 20.0, 1.0e-12, "upper band col1 superdiag");
        ASSERT_EQ_DBL(a[3], 4.0, 1.0e-12, "upper band col1 diag");
        ASSERT_EQ_DBL(a[6], 60.0, 1.0e-12, "upper band col3 superdiag");
        ASSERT_EQ_DBL(a[7], 8.0, 1.0e-12, "upper band col3 diag");
    }

    TEST_CASE("Quick return with zero columns leaves data unchanged");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 2;
        int n = 0;
        int lda = 2;
        int info = -1;
        double a[2] = {7.0, 9.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_DBL(a[0], 7.0, 1.0e-12, "quick return a[0]");
        ASSERT_EQ_DBL(a[1], 9.0, 1.0e-12, "quick return a[1]");
    }
}

int main(void) {
    srand(42);
    test_dlascl_basic();
    print_test_summary("dlascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
