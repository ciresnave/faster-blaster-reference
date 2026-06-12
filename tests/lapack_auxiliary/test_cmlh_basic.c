/* Test for cmlh_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cmlh_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, unsigned int *iseed, float _Complex *work, int *info);

static float _Complex make_fc(float re, float im) {
    float _Complex value;
    __real__ value = re;
    __imag__ value = im;
    return value;
}

static void test_cmlh_basic(void) {
    TEST_SUITE("cmlh_ basic");

    TEST_CASE("stores column-tail norms in tau for generated matrix");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        float _Complex a[6] = {0};
        float _Complex tau[3] = {0};
        unsigned int iseed = 7U;
        float _Complex work[3] = {0};
        int info = -1;

        srand(42);
        cmlh_(&m, &n, a, &lda, tau, &iseed, work, &info);

        ASSERT_EQ_INT(info, 0, "info");
        for (int j = 0; j < n; ++j) {
            float norm_sq = 0.0F;
            for (int i = j; i < m; ++i) {
                float value_re = crealf(a[i + (j * lda)]);
                float value_im = cimagf(a[i + (j * lda)]);
                norm_sq += (value_re * value_re) + (value_im * value_im);
            }
            ASSERT_EQ_FLT(crealf(tau[j]), sqrtf(norm_sq), 1.0e-5F, "tau real matches tail norm");
            ASSERT_EQ_FLT(cimagf(tau[j]), 0.0F, 1.0e-6F, "tau imag is zero");
        }
    }

    TEST_CASE("zero dimensions leave buffers untouched and clear info");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        float _Complex a[1] = {make_fc(1.0F, 2.0F)};
        float _Complex tau[1] = {make_fc(3.0F, 4.0F)};
        unsigned int iseed = 11U;
        float _Complex work[1] = {make_fc(5.0F, 6.0F)};
        int info = -1;

        cmlh_(&m, &n, a, &lda, tau, &iseed, work, &info);

        ASSERT_EQ_INT(info, 0, "info on quick return");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0F, 0.0F, "a preserved on quick return");
        ASSERT_EQ_FLT(cimagf(a[0]), 2.0F, 0.0F, "a imag preserved on quick return");
        ASSERT_EQ_FLT(crealf(tau[0]), 3.0F, 0.0F, "tau preserved on quick return");
        ASSERT_EQ_FLT(cimagf(tau[0]), 4.0F, 0.0F, "tau imag preserved on quick return");
    }
}

int main(void) {
    srand(42);
    test_cmlh_basic();
    print_test_summary("cmlh_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
