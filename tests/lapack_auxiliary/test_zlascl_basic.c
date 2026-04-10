/* Focused tests for zlascl_ */
#include "../test_common.h"

extern void zlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double _Complex *a,
                    int *lda, int *info);

static double _Complex mkz(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zlascl_basic(void) {
    TEST_SUITE("zlascl_ basic");

    TEST_CASE("General matrix scales complex entries by a real factor");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {mkz(1.0, 2.0), mkz(3.0, 4.0), mkz(5.0, 6.0), mkz(7.0, 8.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "general info");
        ASSERT_EQ_DBL(__real__(a[0]), 3.0, 1.0e-12, "general a[0] real");
        ASSERT_EQ_DBL(__imag__(a[0]), 6.0, 1.0e-12, "general a[0] imag");
        ASSERT_EQ_DBL(__real__(a[3]), 21.0, 1.0e-12, "general a[3] real");
        ASSERT_EQ_DBL(__imag__(a[3]), 24.0, 1.0e-12, "general a[3] imag");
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
        double _Complex a[9] = {mkz(1.0, 1.0), mkz(2.0, 2.0), mkz(3.0, 3.0), mkz(4.0, 4.0), mkz(5.0, 5.0),
                                mkz(6.0, 6.0), mkz(7.0, 7.0), mkz(8.0, 8.0), mkz(9.0, 9.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "hessenberg info");
        ASSERT_EQ_DBL(__real__(a[0]), 2.0, 1.0e-12, "hessenberg a11 real");
        ASSERT_EQ_DBL(__real__(a[1]), 4.0, 1.0e-12, "hessenberg a21 real");
        ASSERT_EQ_DBL(__real__(a[2]), 3.0, 1.0e-12, "hessenberg a31 untouched real");
        ASSERT_EQ_DBL(__real__(a[6]), 14.0, 1.0e-12, "hessenberg a13 real");
        ASSERT_EQ_DBL(__imag__(a[8]), 18.0, 1.0e-12, "hessenberg a33 imag");
    }

    TEST_CASE("Zero cfrom reports LAPACK argument error");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        double cfrom = 0.0;
        double cto = 2.0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {mkz(5.0, -1.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, -4, "zero cfrom info");
        ASSERT_EQ_DBL(__real__(a[0]), 5.0, 1.0e-12, "zero cfrom leaves real unchanged");
        ASSERT_EQ_DBL(__imag__(a[0]), -1.0, 1.0e-12, "zero cfrom leaves imag unchanged");
    }

    TEST_CASE("Quick return with zero rows leaves data unchanged");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        double cfrom = 2.0;
        double cto = 6.0;
        int m = 0;
        int n = 2;
        int lda = 1;
        int info = -1;
        double _Complex a[2] = {mkz(7.0, 1.0), mkz(9.0, -2.0)};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_DBL(__real__(a[0]), 7.0, 1.0e-12, "quick return a[0] real");
        ASSERT_EQ_DBL(__imag__(a[1]), -2.0, 1.0e-12, "quick return a[1] imag");
    }
}

int main(void) {
    srand(42);
    test_zlascl_basic();
    print_test_summary("zlascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
