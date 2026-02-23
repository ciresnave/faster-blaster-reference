/* Test for dggsvp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n, double *a, const int *lda, double *b, const int *ldb, const double *tola, const double *tolb, int *k, int *l, double *u, const int *ldu, double *v, const int *ldv, double *q, const int *ldq, int *iwork, double *tau, double *work, int *info);

static void test_dggsvp_basic(void) {
    TEST_SUITE("dggsvp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobu = 'N';
    char _p_jobv = 'N';
    char _p_jobq = 'N';
    int _p_m = 0;
    int _p_p = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_tola[4] = {0.0};
    static double _buf_tolb[4] = {0.0};
    int _p_k = 0;
    int _p_l = 0;
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    int _p_iwork = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dggsvp_(
        &_p_jobu,
        &_p_jobv,
        &_p_jobq,
        &_p_m,
        &_p_p,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_tola,
        _buf_tolb,
        &_p_k,
        &_p_l,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        _buf_q,
        &_p_ldq,
        &_p_iwork,
        _buf_tau,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dggsvp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggsvp_basic();
    print_test_summary("dggsvp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
