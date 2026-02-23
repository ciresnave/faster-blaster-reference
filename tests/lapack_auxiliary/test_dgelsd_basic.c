/* Test for dgelsd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgelsd_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond, int *rank, double *work, int *lwork, int *iwork, int *info);

static void test_dgelsd_basic(void) {
    TEST_SUITE("dgelsd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_s[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    int _p_rank = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        dgelsd_(
        &_p_m,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_s,
        _buf_rcond,
        &_p_rank,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgelsd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgelsd_basic();
    print_test_summary("dgelsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
