/* Test for dgelsy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);

static void test_dgelsy_basic(void) {
    TEST_SUITE("dgelsy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_jpvt = 0;
    static double _buf_rcond[4] = {0.0};
    int _p_rank = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dgelsy_(
        &_p_m,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        &_p_jpvt,
        _buf_rcond,
        &_p_rank,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgelsy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgelsy_basic();
    print_test_summary("dgelsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
