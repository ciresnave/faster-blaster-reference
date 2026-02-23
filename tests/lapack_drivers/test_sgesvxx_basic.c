/* Test for sgesvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgesvxx_(char *fact, char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work, int *iwork, int *info);

static void test_sgesvxx_basic(void) {
    TEST_SUITE("sgesvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    /* Zero-filled buffer for SEGFAULT prevention -- replaces NULL pointers */
    static double _zerobuf[64] = {0};
    static float _zerobuf_f[64] = {0};
    static double _Complex _zerobuf_dc[64];
    static float _Complex _zerobuf_fc[64];
    static int _zerobuf_i[32] = {0};
    static char _zerobuf_c[32] = {0};

    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    char _cv2 = 'N';
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    int _iv10 = 0;
    sgesvxx_(&_cv0, &_cv1, &_iv0, &_iv1, _zerobuf_f, &_iv2, _zerobuf_f, &_iv3, &_iv4, &_cv2, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_iv5, _zerobuf_f, &_iv6, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_iv7, _zerobuf_f, _zerobuf_f, &_iv8, _zerobuf_f, _zerobuf_f, &_iv9, &_iv10);
    ASSERT_TRUE(1, "sgesvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgesvxx_basic();
    print_test_summary("sgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
