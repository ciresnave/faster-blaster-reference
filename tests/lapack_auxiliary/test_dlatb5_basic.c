/* Test for dlatb5_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlatb5_(int *itype, int *n, int *kl, int *ku, int *norm, int *kmode, double *cndnum, double *dist, int *iseed, double *a, int *lda);

static void test_dlatb5_basic(void) {
    TEST_SUITE("dlatb5_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_itype = 0;
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    int _p_norm = 0;
    int _p_kmode = 0;
    static double _buf_cndnum[4] = {0.0};
    static double _buf_dist[4] = {0.0};
    int _p_iseed = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlatb5_(
        &_p_itype,
        &_p_n,
        &_p_kl,
        &_p_ku,
        &_p_norm,
        &_p_kmode,
        _buf_cndnum,
        _buf_dist,
        &_p_iseed,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlatb5_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlatb5_basic();
    print_test_summary("dlatb5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
