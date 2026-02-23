/* Test for dbdqri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dbdqri_(int *n, double *d, double *e, double *u, int *ldu, double *v, int *ldv, double *work, int *info);

static void test_dbdqri_basic(void) {
    TEST_SUITE("dbdqri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dbdqri_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dbdqri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dbdqri_basic();
    print_test_summary("dbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
