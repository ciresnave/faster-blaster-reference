/* Focused tests for clarnt_. */
#include "../test_common.h"

extern void clarnt_(const char *uplo, const char *diag, const int *n, float _Complex *a, const int *lda, int *iseed,
                    const float _Complex *work, int *info);

static void test_clarnt_basic(void) {
    TEST_SUITE("clarnt_ basic");

    TEST_CASE("builds deterministic upper triangular matrix");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int lda = 3;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex a[9];
        float _Complex work[3] = {0};
        int info = -1;

        for (int i = 0; i < 9; ++i) {
            a[i] = (-99.0F) + ((-99.0F) * _Complex_I);
        }

        clarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "success info");

        ASSERT_EQ_FLT(__real__ a[0], 0.5808261857436828F, 2.0e-6F, "clarnt a(1,1) real");
        ASSERT_EQ_FLT(__imag__ a[0], -0.3662169930484841F, 2.0e-6F, "clarnt a(1,1) imag");
        ASSERT_EQ_FLT(__real__ a[3], 0.3382618613329291F, 2.0e-6F, "clarnt a(1,2) real");
        ASSERT_EQ_FLT(__imag__ a[3], -0.7020972049570675F, 2.0e-6F, "clarnt a(1,2) imag");
        ASSERT_EQ_FLT(__real__ a[4], -0.7336111976940640F, 2.0e-6F, "clarnt a(2,2) real");
        ASSERT_EQ_FLT(__imag__ a[4], -0.41691749955287666F, 2.0e-6F, "clarnt a(2,2) imag");
        ASSERT_EQ_FLT(__real__ a[6], 0.03383163661802713F, 2.0e-6F, "clarnt a(1,3) real");
        ASSERT_EQ_FLT(__imag__ a[6], 0.7374412893032498F, 2.0e-6F, "clarnt a(1,3) imag");
        ASSERT_EQ_FLT(__real__ a[7], -0.05589399794199628F, 2.0e-6F, "clarnt a(2,3) real");
        ASSERT_EQ_FLT(__imag__ a[7], -0.769480399013436F, 2.0e-6F, "clarnt a(2,3) imag");
        ASSERT_EQ_FLT(__real__ a[8], -0.4047567171150671F, 2.0e-6F, "clarnt a(3,3) real");
        ASSERT_EQ_FLT(__imag__ a[8], 0.3158566330273255F, 2.0e-6F, "clarnt a(3,3) imag");
        ASSERT_EQ_FLT(__real__ a[1], 0.0F, 0.0F, "clarnt lower triangle zeroed real");
        ASSERT_EQ_FLT(__imag__ a[1], 0.0F, 0.0F, "clarnt lower triangle zeroed imag");
        ASSERT_EQ_FLT(__real__ a[2], 0.0F, 0.0F, "clarnt lower triangle second zero real");
        ASSERT_EQ_FLT(__imag__ a[2], 0.0F, 0.0F, "clarnt lower triangle second zero imag");
        ASSERT_EQ_FLT(__real__ a[5], 0.0F, 0.0F, "clarnt lower triangle third zero real");
        ASSERT_EQ_FLT(__imag__ a[5], 0.0F, 0.0F, "clarnt lower triangle third zero imag");
        ASSERT_EQ_INT(iseed[0], 1616, "clarnt seed0");
        ASSERT_EQ_INT(iseed[1], 76, "clarnt seed1");
        ASSERT_EQ_INT(iseed[2], 1225, "clarnt seed2");
        ASSERT_EQ_INT(iseed[3], 2261, "clarnt seed3");
    }

    TEST_CASE("supports unit diagonal lower triangular output and argument checks");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 3;
        int lda = 3;
        int iseed[4] = {321, 0, 0, 0};
        float _Complex a[9];
        float _Complex work[3] = {0};
        int info = -1;

        for (int i = 0; i < 9; ++i) {
            a[i] = 5.0F + (6.0F * _Complex_I);
        }

        clarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "unit lower info");
        ASSERT_EQ_FLT(__real__ a[0], 1.0F, 0.0F, "unit diagonal 0");
        ASSERT_EQ_FLT(__imag__ a[0], 0.0F, 0.0F, "unit diagonal 0 imag");
        ASSERT_EQ_FLT(__real__ a[4], 1.0F, 0.0F, "unit diagonal 1");
        ASSERT_EQ_FLT(__imag__ a[4], 0.0F, 0.0F, "unit diagonal 1 imag");
        ASSERT_EQ_FLT(__real__ a[3], 0.0F, 0.0F, "upper triangle zeroed");
        ASSERT_EQ_FLT(__imag__ a[3], 0.0F, 0.0F, "upper triangle imag zeroed");

        uplo = 'X';
        clarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, -1, "invalid uplo");

        uplo = 'L';
        lda = 2;
        clarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, -5, "invalid lda");

        n = 0;
        lda = 1;
        info = -1;
        clarnt_(&uplo, &diag, &n, a, &lda, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
    }
}

int main(void) {
    test_clarnt_basic();
    print_test_summary("clarnt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
