
#include "../test_common.h"

#ifdef complex
#undef complex
#endif

#if defined(_WIN64)
typedef long long BLASLONG;
typedef unsigned long long BLASULONG;
#else
typedef long BLASLONG;
typedef unsigned long BLASULONG;
#endif

#ifdef LAPACK_ILP64
typedef BLASLONG blasint;
#else
typedef int blasint;
#endif

typedef blasint integer;
typedef double doublereal;
typedef struct { doublereal r, i; } doublecomplex;

extern void zggsvd3_(char *jobu, char *jobv, char *jobq, integer *m, integer *n, integer *p, integer *k, integer *l,
                     doublecomplex *a, integer *lda, doublecomplex *b, integer *ldb, doublereal *alpha,
                     doublereal *beta, doublecomplex *u, integer *ldu, doublecomplex *v, integer *ldv, doublecomplex *q,
                     integer *ldq, doublecomplex *work, integer *lwork, doublereal *rwork, integer *iwork,
                     integer *info);

static doublecomplex make_doublecomplex(doublereal real_part, doublereal imag_part) {
    doublecomplex value;
    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void test_zggsvd3_basic(void) {
    TEST_SUITE("zggsvd3_ basic");

    TEST_CASE("Input validation");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        integer m = -1;
        integer n = 1;
        integer p = 1;
        integer k = 0;
        integer l = 0;
        integer lda = 1;
        integer ldb = 1;
        integer ldu = 1;
        integer ldv = 1;
        integer ldq = 1;
        integer lwork = 64;
        integer iwork[1] = {0};
        integer info = 0;
        doublereal alpha[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal rwork[8] = {0.0};
        doublecomplex a[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex b[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex u[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex v[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex q[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex work[64] = {make_doublecomplex(0.0, 0.0)};

        zggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -4, "zggsvd3_ rejects negative m");
    }

    TEST_CASE("Workspace query");
    {
        char jobu = 'N';
        char jobv = 'N';
        char jobq = 'N';
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer k = -1;
        integer l = -1;
        integer lda = 1;
        integer ldb = 1;
        integer ldu = 1;
        integer ldv = 1;
        integer ldq = 1;
        integer lwork = -1;
        integer iwork[1] = {0};
        integer info = -1;
        doublereal alpha[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal rwork[8] = {0.0};
        doublecomplex a[1] = {make_doublecomplex(1.0, 0.0)};
        doublecomplex b[1] = {make_doublecomplex(1.0, 0.0)};
        doublecomplex u[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex v[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex q[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex work[1] = {make_doublecomplex(0.0, 0.0)};

        zggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "zggsvd3_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0, "zggsvd3_ reports nontrivial workspace");
        ASSERT_EQ_DBL(work[0].i, 0.0, 1.0e-12, "zggsvd3_ workspace query leaves zero imaginary part");
    }

    TEST_CASE("1x1 magnitude ratios and identities");
    {
        char jobu = 'U';
        char jobv = 'V';
        char jobq = 'Q';
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer k = -1;
        integer l = -1;
        integer lda = 1;
        integer ldb = 1;
        integer ldu = 1;
        integer ldv = 1;
        integer ldq = 1;
        integer lwork = 64;
        integer iwork[1] = {0};
        integer info = -1;
        doublereal alpha[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal rwork[8] = {0.0};
        doublecomplex a[1] = {make_doublecomplex(3.0, 4.0)};
        doublecomplex b[1] = {make_doublecomplex(4.0, 3.0)};
        doublecomplex u[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex v[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex q[1] = {make_doublecomplex(0.0, 0.0)};
        doublecomplex work[64] = {make_doublecomplex(0.0, 0.0)};

        zggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "zggsvd3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "zggsvd3_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "zggsvd3_ fallback sets l to min(n,p)");
        ASSERT_EQ_DBL(alpha[0], 0.7071067811865476, 1.0e-12, "zggsvd3_ alpha uses complex magnitudes");
        ASSERT_EQ_DBL(beta[0], 0.7071067811865476, 1.0e-12, "zggsvd3_ beta uses complex magnitudes");
        ASSERT_EQ_DBL(fabs(u[0].r), 1.0, 1.0e-12, "zggsvd3_ produces unit-magnitude U factor");
        ASSERT_EQ_DBL(u[0].i, 0.0, 1.0e-12, "zggsvd3_ U identity has zero imaginary part");
        ASSERT_EQ_DBL(fabs(v[0].r), 1.0, 1.0e-12, "zggsvd3_ produces unit-magnitude V factor");
        ASSERT_EQ_DBL(v[0].i, 0.0, 1.0e-12, "zggsvd3_ V identity has zero imaginary part");
        ASSERT_EQ_DBL(fabs(q[0].r), 1.0, 1.0e-12, "zggsvd3_ produces unit-magnitude Q factor");
        ASSERT_EQ_DBL(q[0].i, 0.0, 1.0e-12, "zggsvd3_ Q identity has zero imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zggsvd3_basic();
    print_test_summary("zggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
