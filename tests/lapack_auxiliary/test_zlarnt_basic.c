/* Focused tests for zlarnt_. */
#include "../test_common.h"

extern void zlarnt_(const char *uplo, const char *diag, const int *n, double _Complex *a, const int *lda, int *iseed,
                    const double *work, int *info);

static void test_zlarnt_basic(void) {
    TEST_SUITE("zlarnt_ basic");

    TEST_CASE("builds deterministic upper triangular matrix");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int lda = 3;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex a[9];
        double work[3] = {0};
        int info = -1;

        for (int i = 0; i < 9; ++i) {
            a[i] = (-99.0) + ((-99.0) * _Complex_I);
        }

        zlarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "success info");

        ASSERT_EQ_DBL(__real__ a[0], 0.5808261857436828, 1.0e-12, "zlarnt a(1,1) real");
        ASSERT_EQ_DBL(__imag__ a[0], -0.3662169930484841, 1.0e-12, "zlarnt a(1,1) imag");
        ASSERT_EQ_DBL(__real__ a[3], 0.3382618613329291, 1.0e-12, "zlarnt a(1,2) real");
        ASSERT_EQ_DBL(__imag__ a[3], -0.7020972049570675, 1.0e-12, "zlarnt a(1,2) imag");
        ASSERT_EQ_DBL(__real__ a[4], -0.7336111976940640, 1.0e-12, "zlarnt a(2,2) real");
        ASSERT_EQ_DBL(__imag__ a[4], -0.41691749955287666, 1.0e-12, "zlarnt a(2,2) imag");
        ASSERT_EQ_DBL(__real__ a[6], 0.03383163661802713, 1.0e-12, "zlarnt a(1,3) real");
        ASSERT_EQ_DBL(__imag__ a[6], 0.7374412893032498, 1.0e-12, "zlarnt a(1,3) imag");
        ASSERT_EQ_DBL(__real__ a[7], -0.05589399794199628, 1.0e-12, "zlarnt a(2,3) real");
        ASSERT_EQ_DBL(__imag__ a[7], -0.769480399013436, 1.0e-12, "zlarnt a(2,3) imag");
        ASSERT_EQ_DBL(__real__ a[8], -0.4047567171150671, 1.0e-12, "zlarnt a(3,3) real");
        ASSERT_EQ_DBL(__imag__ a[8], 0.3158566330273255, 1.0e-12, "zlarnt a(3,3) imag");
        ASSERT_EQ_DBL(__real__ a[1], 0.0, 0.0, "zlarnt lower triangle zeroed real");
        ASSERT_EQ_DBL(__imag__ a[1], 0.0, 0.0, "zlarnt lower triangle zeroed imag");
        ASSERT_EQ_DBL(__real__ a[2], 0.0, 0.0, "zlarnt lower triangle second zero real");
        ASSERT_EQ_DBL(__imag__ a[2], 0.0, 0.0, "zlarnt lower triangle second zero imag");
        ASSERT_EQ_DBL(__real__ a[5], 0.0, 0.0, "zlarnt lower triangle third zero real");
        ASSERT_EQ_DBL(__imag__ a[5], 0.0, 0.0, "zlarnt lower triangle third zero imag");
        ASSERT_EQ_INT(iseed[0], 1616, "zlarnt seed0");
        ASSERT_EQ_INT(iseed[1], 76, "zlarnt seed1");
        ASSERT_EQ_INT(iseed[2], 1225, "zlarnt seed2");
        ASSERT_EQ_INT(iseed[3], 2261, "zlarnt seed3");
    }

    TEST_CASE("supports unit diagonal lower triangular output and argument checks");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 3;
        int lda = 3;
        int iseed[4] = {321, 0, 0, 0};
        double _Complex a[9];
        double work[3] = {0};
        int info = -1;

        for (int i = 0; i < 9; ++i) {
            a[i] = 5.0 + (6.0 * _Complex_I);
        }

        zlarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "unit lower info");
        ASSERT_EQ_DBL(__real__ a[0], 1.0, 0.0, "unit diagonal 0");
        ASSERT_EQ_DBL(__imag__ a[0], 0.0, 0.0, "unit diagonal 0 imag");
        ASSERT_EQ_DBL(__real__ a[4], 1.0, 0.0, "unit diagonal 1");
        ASSERT_EQ_DBL(__imag__ a[4], 0.0, 0.0, "unit diagonal 1 imag");
        ASSERT_EQ_DBL(__real__ a[3], 0.0, 0.0, "upper triangle zeroed");
        ASSERT_EQ_DBL(__imag__ a[3], 0.0, 0.0, "upper triangle imag zeroed");

        uplo = 'X';
        zlarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, -1, "invalid uplo");

        uplo = 'L';
        lda = 2;
        zlarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, -5, "invalid lda");

        n = 0;
        lda = 1;
        info = -1;
        zlarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
    }
}

int main(void) {
    test_zlarnt_basic();
    print_test_summary("zlarnt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
