/* Test for dlalsa_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlalsa_(int *icompq, int *smlsiz, int *n, int *nrhs, double *b, int *ldb, double *bx, int *ldbx, double *u,
                    int *ldu, double *vt, int *ldvt, int *k, double *difl, double *difr, double *z, double *poles,
                    int *givcol, int *ldgcol, int *perm, double *givnum, double *c, double *s, double *work, int *lwork,
                    int *iwork, int *info);

static void test_dlalsa_validates_parameters(void) {
    int icompq = 0;
    int smlsiz = 0;
    int n = -1;
    int nrhs = 1;
    double b[4] = {1.0, 2.0, 3.0, 4.0};
    int ldb = 2;
    double bx[4] = {5.0, 6.0, 7.0, 8.0};
    int ldbx = 1;
    double u[1] = {0.0};
    int ldu = 0;
    double vt[1] = {0.0};
    int ldvt = 0;
    int k = 0;
    double difl[1] = {0.0};
    double difr[1] = {0.0};
    double z[1] = {0.0};
    double poles[1] = {0.0};
    int givcol = 0;
    int ldgcol = 0;
    int perm = 0;
    double givnum[1] = {0.0};
    double c[1] = {0.0};
    double s[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 0;
    int iwork = 0;
    int info = 0;

    dlalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -3, "dlalsa_ negative n info");

    n = 1;
    nrhs = -1;
    info = 0;
    dlalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -4, "dlalsa_ negative nrhs info");

    nrhs = 1;
    ldb = 0;
    info = 0;
    dlalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);
    ASSERT_EQ_INT(info, -6, "dlalsa_ short ldb info");
}

static void test_dlalsa_zero_size_preserves_bx(void) {
    int icompq = 0;
    int smlsiz = 0;
    int n = 0;
    int nrhs = 2;
    double b[1] = {1.0};
    int ldb = 0;
    double bx[2] = {7.0, 8.0};
    int ldbx = 0;
    double u[1] = {0.0};
    int ldu = 0;
    double vt[1] = {0.0};
    int ldvt = 0;
    int k = 0;
    double difl[1] = {0.0};
    double difr[1] = {0.0};
    double z[1] = {0.0};
    double poles[1] = {0.0};
    int givcol = 0;
    int ldgcol = 0;
    int perm = 0;
    double givnum[1] = {0.0};
    double c[1] = {0.0};
    double s[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 0;
    int iwork = 0;
    int info = -1;

    dlalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);

    ASSERT_EQ_INT(info, 0, "dlalsa_ zero-size info");
    ASSERT_EQ_DBL(bx[0], 7.0, 0.0, "dlalsa_ zero-size preserves bx[0]");
    ASSERT_EQ_DBL(bx[1], 8.0, 0.0, "dlalsa_ zero-size preserves bx[1]");
}

static void test_dlalsa_copies_only_active_block(void) {
    int icompq = 1;
    int smlsiz = 2;
    int n = 2;
    int nrhs = 2;
    double b[6] = {
        1.0, 2.0, 99.0, 3.0, 4.0, 98.0,
    };
    int ldb = 3;
    double bx[8] = {
        -1.0, -2.0, -3.0, -4.0, -5.0, -6.0, -7.0, -8.0,
    };
    int ldbx = 4;
    double u[1] = {5.0};
    int ldu = 1;
    double vt[1] = {6.0};
    int ldvt = 1;
    int k = 0;
    double difl[1] = {7.0};
    double difr[1] = {8.0};
    double z[1] = {9.0};
    double poles[1] = {10.0};
    int givcol = 11;
    int ldgcol = 12;
    int perm = 13;
    double givnum[1] = {14.0};
    double c[1] = {15.0};
    double s[1] = {16.0};
    double work[1] = {17.0};
    int lwork = 1;
    int iwork = 18;
    int info = -1;

    dlalsa_(&icompq, &smlsiz, &n, &nrhs, b, &ldb, bx, &ldbx, u, &ldu, vt, &ldvt, &k, difl, difr, z, poles, &givcol,
            &ldgcol, &perm, givnum, c, s, work, &lwork, &iwork, &info);

    ASSERT_EQ_INT(info, 0, "dlalsa_ valid info");
    ASSERT_EQ_DBL(bx[0], 1.0, 0.0, "dlalsa_ valid bx(0,0)");
    ASSERT_EQ_DBL(bx[1], 2.0, 0.0, "dlalsa_ valid bx(1,0)");
    ASSERT_EQ_DBL(bx[4], 3.0, 0.0, "dlalsa_ valid bx(0,1)");
    ASSERT_EQ_DBL(bx[5], 4.0, 0.0, "dlalsa_ valid bx(1,1)");
    ASSERT_EQ_DBL(bx[2], -3.0, 0.0, "dlalsa_ valid preserves padding 0");
    ASSERT_EQ_DBL(bx[3], -4.0, 0.0, "dlalsa_ valid preserves padding 1");
    ASSERT_EQ_DBL(bx[6], -7.0, 0.0, "dlalsa_ valid preserves padding 2");
    ASSERT_EQ_DBL(bx[7], -8.0, 0.0, "dlalsa_ valid preserves padding 3");
}

static void test_dlalsa_basic(void) {
    TEST_SUITE("dlalsa_ basic");

    TEST_CASE("validates parameters");
    test_dlalsa_validates_parameters();

    TEST_CASE("zero size preserves bx");
    test_dlalsa_zero_size_preserves_bx();

    TEST_CASE("valid input copies only active block");
    test_dlalsa_copies_only_active_block();
}

int main(void) {
    srand(42);
    test_dlalsa_basic();
    print_test_summary("dlalsa_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
