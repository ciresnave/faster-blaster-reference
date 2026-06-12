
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
typedef float real;
typedef struct { real r, i; } complex;

extern void cggsvd3_(char *jobu, char *jobv, char *jobq, integer *m, integer *n, integer *p, integer *k, integer *l,
                     complex *a, integer *lda, complex *b, integer *ldb, real *alpha, real *beta, complex *u,
                     integer *ldu, complex *v, integer *ldv, complex *q, integer *ldq, complex *work, integer *lwork,
                     real *rwork, integer *iwork, integer *info);

static complex make_complex(real real_part, real imag_part) {
    complex value;
    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void test_cggsvd3_basic(void) {
    TEST_SUITE("cggsvd3_ basic");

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
        real alpha[1] = {0.0F};
        real beta[1] = {0.0F};
        real rwork[8] = {0.0F};
        complex a[1] = {make_complex(0.0F, 0.0F)};
        complex b[1] = {make_complex(0.0F, 0.0F)};
        complex u[1] = {make_complex(0.0F, 0.0F)};
        complex v[1] = {make_complex(0.0F, 0.0F)};
        complex q[1] = {make_complex(0.0F, 0.0F)};
        complex work[64] = {make_complex(0.0F, 0.0F)};

        cggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -4, "cggsvd3_ rejects negative m");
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
        real alpha[1] = {0.0F};
        real beta[1] = {0.0F};
        real rwork[8] = {0.0F};
        complex a[1] = {make_complex(1.0F, 0.0F)};
        complex b[1] = {make_complex(1.0F, 0.0F)};
        complex u[1] = {make_complex(0.0F, 0.0F)};
        complex v[1] = {make_complex(0.0F, 0.0F)};
        complex q[1] = {make_complex(0.0F, 0.0F)};
        complex work[1] = {make_complex(0.0F, 0.0F)};

        cggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "cggsvd3_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0F, "cggsvd3_ reports nontrivial workspace");
        ASSERT_EQ_FLT(work[0].i, 0.0F, 1.0e-6F, "cggsvd3_ workspace query leaves zero imaginary part");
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
        real alpha[1] = {0.0F};
        real beta[1] = {0.0F};
        real rwork[8] = {0.0F};
        complex a[1] = {make_complex(3.0F, 4.0F)};
        complex b[1] = {make_complex(4.0F, 3.0F)};
        complex u[1] = {make_complex(0.0F, 0.0F)};
        complex v[1] = {make_complex(0.0F, 0.0F)};
        complex q[1] = {make_complex(0.0F, 0.0F)};
        complex work[64] = {make_complex(0.0F, 0.0F)};

        cggsvd3_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l, a, &lda, b, &ldb, alpha, beta, u, &ldu, v, &ldv, q, &ldq,
                 work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, "cggsvd3_ 1x1 case succeeds");
        ASSERT_EQ_INT(k, 0, "cggsvd3_ fallback leaves k at zero");
        ASSERT_EQ_INT(l, 1, "cggsvd3_ fallback sets l to min(n,p)");
        ASSERT_EQ_FLT(alpha[0], 0.70710677F, 1.0e-5F, "cggsvd3_ alpha uses complex magnitudes");
        ASSERT_EQ_FLT(beta[0], 0.70710677F, 1.0e-5F, "cggsvd3_ beta uses complex magnitudes");
        ASSERT_EQ_FLT(fabsf(u[0].r), 1.0F, 1.0e-6F, "cggsvd3_ produces unit-magnitude U factor");
        ASSERT_EQ_FLT(u[0].i, 0.0F, 1.0e-6F, "cggsvd3_ U identity has zero imaginary part");
        ASSERT_EQ_FLT(fabsf(v[0].r), 1.0F, 1.0e-6F, "cggsvd3_ produces unit-magnitude V factor");
        ASSERT_EQ_FLT(v[0].i, 0.0F, 1.0e-6F, "cggsvd3_ V identity has zero imaginary part");
        ASSERT_EQ_FLT(fabsf(q[0].r), 1.0F, 1.0e-6F, "cggsvd3_ produces unit-magnitude Q factor");
        ASSERT_EQ_FLT(q[0].i, 0.0F, 1.0e-6F, "cggsvd3_ Q identity has zero imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cggsvd3_basic();
    print_test_summary("cggsvd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
