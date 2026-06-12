/* test_lapack_drivers.c */
#include "test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef int blasint;


extern void sgges_(char *jobvsl, char *jobvsr, char *sort, void* selctg, int *n, float *a, int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr, int *ldvsr, float *work, int *lwork, int *bwork, int *info);
extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);
extern void sggesx_(char *jobvsl, char *jobvsr, char *sort, void *selctg, char *sense, int *n, float *a, int *lda,
                    float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl,
                    float *vsr, int *ldvsr, float *rconde, float *rcondv, float *work, int *lwork, int *iwork,
                    int *liwork, int *bwork, int *info);
extern void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda, float *b, int *ldb,
                    float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo,
                    int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde, float *rcondv,
                    float *work, int *lwork, int *iwork, int *bwork, int *info);
extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq, float *work, int *iwork, int *info);
extern void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
                    float *q, int *iq, float *work, int *iwork, int *info);
extern void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt,
                    double *q, int *iq, double *work, int *iwork, int *info);
extern void cbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float _Complex *u, int *ldu,
                    float _Complex *vt, int *ldvt, float *q, int *iq, float *work, int *iwork, int *info);
extern void zbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double _Complex *u, int *ldu,
                    double _Complex *vt, int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);
extern void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
extern void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
extern void cgeesx_(char *jobvs, char *sort, int (*select)(float _Complex *), char *sense, int *n, float _Complex *a,
                    int *lda, int *sdim, float _Complex *w, float _Complex *vs, int *ldvs, float *rconde, float *rcondv,
                    float _Complex *work, int *lwork, float *rwork, int *bwork, int *info);
extern void zgeesx_(char *jobvs, char *sort, int (*select)(double _Complex *), char *sense, int *n, double _Complex *a,
                    int *lda, int *sdim, double _Complex *w, double _Complex *vs, int *ldvs, double *rconde,
                    double *rcondv, double _Complex *work, int *lwork, double *rwork, int *bwork, int *info);
extern void sgbsv_(blasint *n, blasint *kl, blasint *ku, blasint *nrhs, float *ab, blasint *ldab, blasint *ipiv,
                   float *b, blasint *ldb, blasint *info);
extern void sgtsv_(blasint *n, blasint *nrhs, float *dl, float *d, float *du, float *b, blasint *ldb, blasint *info);
extern void sposvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float *a, blasint *lda, float *af, blasint *ldaf,
                    char *equed, float *s, float *b, blasint *ldb, float *x, blasint *ldx, float *rcond, float *ferr,
                    float *berr, float *work, blasint *iwork, blasint *info);
extern void ssysvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float *a, blasint *lda, float *af, blasint *ldaf,
                    blasint *ipiv, float *b, blasint *ldb, float *x, blasint *ldx, float *rcond, float *ferr,
                    float *berr, float *work, blasint *lwork, blasint *iwork, blasint *info);
extern void chesvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float _Complex *a, blasint *lda,
                    float _Complex *af, blasint *ldaf, blasint *ipiv, float _Complex *b, blasint *ldb,
                    float _Complex *x, blasint *ldx, float *rcond, float *ferr, float *berr, float _Complex *work,
                    blasint *lwork, float *rwork, blasint *info);

extern void sgelsy_(blasint *m, blasint *n, blasint *nrhs, float *a, blasint *lda, float *b, blasint *ldb,
                    blasint *jpvt, float *rcond, blasint *rank, float *work, blasint *lwork, blasint *info);
extern void sgelsd_(blasint *m, blasint *n, blasint *nrhs, float *a, blasint *lda, float *b, blasint *ldb, float *s,
                    float *rcond, blasint *rank, float *work, blasint *lwork, blasint *iwork, blasint *info);

extern void ssyev_(char *jobz, char *uplo, blasint *n, float *a, blasint *lda, float *w, float *work, blasint *lwork,
                   blasint *info);
extern void cheev_(char *jobz, char *uplo, blasint *n, float _Complex *a, blasint *lda, float *w, float _Complex *work,
                   blasint *lwork, float *rwork, blasint *info);

void test_lin_solvers(void) {
    TEST_SUITE("Linear System Solvers");
    TEST_CASE("sgbsv_");
    {
        blasint n = 3, kl = 1, ku = 1, nrhs = 1, ldab = 4, ldb = 3, info = 1;
        float ab[12] = {0, 0, -1, -1, 0, 2, 2, 2, -1, -1, 0, 0};
        blasint ipiv[3] = {0};
        float b[3] = {1, 0, 1};
        sgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "sgbsv info is zero");
        /* sgbsv actually works so B should be changed from its original {1, 0, 1} */
        /* If it's a stub, it won't change B. But sgbsv IS implemented! */
    }
    TEST_CASE("sgtsv_");
    {
        blasint n = 3, nrhs = 1, ldb = 3, info = -1;
        float dl[2] = {-1, -1}, d[3] = {2, 2, 2}, du[2] = {-1, -1}, b[3] = {1, 0, 1};
        sgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "sgtsv info is zero");
        ASSERT_TRUE(b[0] != 1.0f || b[1] != 0.0f, "sgtsv modifies b");
    }
    TEST_CASE("sposvx_");
    {
        char fact = 'N', uplo = 'U', equed = 'N';
        blasint n = 2, nrhs = 1, lda = 2, ldaf = 2, ldb = 2, ldx = 2, info = -1;
        float a[4] = {2, -1, -1, 2}, af[4] = {0}, s[2] = {0}, b[2] = {1, 0}, x[2] = {0}, rcond = 0, ferr = 0, berr = 0,
              work[6];
        blasint iwork[2];
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &ferr, &berr, work,
                iwork, &info);
        ASSERT_EQ_INT(info, 0, "sposvx info is zero");
        ASSERT_TRUE(x[0] != 0.0f, "sposvx modifies x");
    }
    TEST_CASE("ssysvx_");
    {
        char fact = 'N', uplo = 'U';
        blasint n = 2, nrhs = 1, lda = 2, ldaf = 2, ldb = 2, ldx = 2, lwork = 6, info = -1;
        float a[4] = {1, 2, 2, 1}, af[4] = {0}, b[2] = {1, 1}, x[2] = {0}, rcond = 0, ferr = 0, berr = 0, work[6];
        blasint ipiv[2] = {0}, iwork[2];
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, &ferr, &berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, 0, "ssysvx info is zero");
        ASSERT_TRUE(x[0] != 0.0f, "ssysvx modifies x");
    }
    TEST_CASE("chesvx_");
    {
        char fact = 'N', uplo = 'U';
        blasint n = 2, nrhs = 1, lda = 2, ldaf = 2, ldb = 2, ldx = 2, lwork = 6, info = -1;
        float _Complex a[4] = {1, 2, 2, 1}, af[4] = {0}, b[2] = {1, 1}, x[2] = {0}, work[6];
        float rcond = 0, ferr = 0, berr = 0, rwork[2] = {0};
        blasint ipiv[2] = {0};
        chesvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, &ferr, &berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, 0, "chesvx info is zero");
        ASSERT_TRUE(crealf(x[0]) != 0.0f, "chesvx modifies x");
    }
}

void test_least_squares(void) {
    TEST_SUITE("Least Squares");
    TEST_CASE("sgelsy_");
    {
        blasint m = 2, n = 2, nrhs = 1, lda = 2, ldb = 2, rank = 0, lwork = 6, info = -1;
        float a[4] = {1, 2, 2, 1}, b[2] = {1, 1}, rcond = 0, work[6];
        blasint jpvt[2] = {0};
        sgelsy_(&m, &n, &nrhs, a, &lda, b, &ldb, jpvt, &rcond, &rank, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgelsy info is zero");
        ASSERT_TRUE(b[0] != 1.0f || b[1] != 1.0f, "sgelsy modifies b");
    }
    TEST_CASE("sgelsd_");
    {
        blasint m = 2, n = 2, nrhs = 1, lda = 2, ldb = 2, rank = 0, info = -1;
        float a[4] = {1, 2, 2, 1}, b[2] = {1, 1}, s[2] = {0}, rcond = 0.0f;
        float work_query[1];
        blasint lwork = -1;
        blasint iwork[16] = {0};

        sgelsd_(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work_query, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sgelsd workspace query succeeds");

        lwork = (blasint)(work_query[0] > 32.0f ? work_query[0] : 32.0f);
        float *work = (float *)malloc((size_t)lwork * sizeof(float));
        ASSERT_TRUE(work != NULL, "sgelsd work allocation succeeds");

        if (work != NULL) {
            float a_run[4] = {1, 2, 2, 1};
            float b_run[2] = {1, 1};
            sgelsd_(&m, &n, &nrhs, a_run, &lda, b_run, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);
            ASSERT_EQ_INT(info, 0, "sgelsd info is zero");
            ASSERT_TRUE(b_run[0] != 1.0f || b_run[1] != 1.0f, "sgelsd modifies b");
            free(work);
        }
    }
}

void test_eigenvalue(void) {
    TEST_SUITE("Eigenvalue");
    TEST_CASE("ssyev_");
    {
        char jobz = 'V', uplo = 'U';
        blasint n = 2, lda = 2, lwork = 6, info = -1;
        float a[4] = {1, 1, 1, 1}, w[2] = {0}, work[6];
        ssyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyev info is zero");
        /* Eigenvalues of all-ones matrix are 0 and 2 */
        ASSERT_TRUE(fabsf(w[0] - 0.0F) < 1e-4F, "ssyev eigenvalue 1 is correct");
        ASSERT_TRUE(fabsf(w[1] - 2.0F) < 1e-4F, "ssyev eigenvalue 2 is correct");
    }
    TEST_CASE("cheev_");
    {
        char jobz = 'V', uplo = 'U';
        blasint n = 2, lda = 2, lwork = 6, info = -1;
        float _Complex a[4] = {1, 1, 1, 1}, work[6];
        float w[2] = {0}, rwork[6];
        cheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "cheev info is zero");
        ASSERT_TRUE(fabsf(w[0] - 0.0F) < 1e-4F, "cheev eigenvalue 1 is correct");
        ASSERT_TRUE(fabsf(w[1] - 2.0F) < 1e-4F, "cheev eigenvalue 2 is correct");
    }
}

extern void sgesvd_(char *jobu, char *jobvt, blasint *m, blasint *n, float *a, blasint *lda, float *s, float *u,
                    blasint *ldu, float *vt, blasint *ldvt, float *work, blasint *lwork, blasint *info);
extern void sgesdd_(char *jobz, blasint *m, blasint *n, float *a, blasint *lda, float *s, float *u, blasint *ldu,
                    float *vt, blasint *ldvt, float *work, blasint *lwork, blasint *iwork, blasint *info);

void test_svd(void) {
    TEST_SUITE("SVD");
    TEST_CASE("sgesvd_");
    {
        char jobu = 'N', jobvt = 'N';
        blasint m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 64, info = -1;
        float a[4] = {1, 1, 1, 1}, s[2] = {0}, u[1], vt[1], work[64];
        sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgesvd info is zero");
        /* SVD of all-ones matrix should have singular values 2 and 0 */
        ASSERT_TRUE(fabsf(s[0] - 2.0F) < 1e-4F, "sgesvd singular value 1 is correct");
        ASSERT_TRUE(fabsf(s[1] - 0.0F) < 1e-4F, "sgesvd singular value 2 is correct");
    }
    TEST_CASE("sgesdd_");
    {
        char jobz = 'N';
        blasint m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 64, info = -1;
        float a[4] = {1, 1, 1, 1}, s[2] = {0}, u[1], vt[1], work[64];
        blasint iwork[16] = {0};
        sgesdd_(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sgesdd info is zero");
        /* SVD of all-ones matrix should have singular values 2 and 0 */
        ASSERT_TRUE(fabsf(s[0] - 2.0F) < 1e-4F, "sgesdd singular value 1 is correct");
        ASSERT_TRUE(fabsf(s[1] - 0.0F) < 1e-4F, "sgesdd singular value 2 is correct");
    }
}

extern void ssygv_(blasint *itype, char *jobz, char *uplo, blasint *n, float *a, blasint *lda, float *b, blasint *ldb,
                   float *w, float *work, blasint *lwork, blasint *info);
extern void chegv_(blasint *itype, char *jobz, char *uplo, blasint *n, float _Complex *a, blasint *lda, float _Complex *b,
                   blasint *ldb, float *w, float _Complex *work, blasint *lwork, float *rwork, blasint *info);

void test_generalized_eigenvalue(void) {
    TEST_SUITE("Generalized Eigenvalue");
    TEST_CASE("ssygv_");
    {
        blasint itype = 1;
        char jobz = 'N', uplo = 'U';
        blasint n = 2, lda = 2, ldb = 2, lwork = 6, info = -1;
        float a[4] = {2, 1, 1, 2}, b[4] = {1, 0, 0, 1}, w[2] = {0}, work[6];
        ssygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ssygv info is zero");
        ASSERT_TRUE(fabsf(w[0] - 1.0F) < 1e-4F, "ssygv eigenvalue 1 is correct");
    }
    TEST_CASE("chegv_");
    {
        blasint itype = 1;
        char jobz = 'N', uplo = 'U';
        blasint n = 2, lda = 2, ldb = 2, lwork = 6, info = -1;
        float _Complex a[4] = {2, 1, 1, 2}, b[4] = {1, 0, 0, 1}, work[6];
        float w[2] = {0}, rwork[6];
        chegv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chegv info is zero");
        ASSERT_TRUE(fabsf(w[0] - 1.0F) < 1e-4F, "chegv eigenvalue 1 is correct");
    }
}


extern void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), int *n,
                   float *a, int *lda, int *sdim, float *wr, float *wi, float *vs, int *ldvs,
                   float *work, int *lwork, int *bwork, int *info);

extern void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n,
                   double *a, int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs,
                   double *work, int *lwork, int *bwork, int *info);

extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda,
                   float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
                   float *work, int *lwork, int *info);

extern void dgeev_(char *jobvl, char *jobvr, int *n, double *a, int *lda,
                   double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
                   double *work, int *lwork, int *info);

extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);

void test_nonsym_eigenvalue(void) {
    TEST_SUITE("Non-Symmetric Eigenvalue");
    TEST_CASE("sgeev_");
    {
        char jobvl = 'N', jobvr = 'N';
        int n = 2, lda = 2, ldvl = 1, ldvr = 1, lwork = 4*2, info = -1;
        float a[4] = {1.0f, 0.0f, 0.0f, 2.0f}; // Identity-like, diag: 1, 2
        float wr[2] = {0.0f, 0.0f}, wi[2] = {0.0f, 0.0f};
        float vl[1], vr[1], work[8];
        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgeev info is zero");
        ASSERT_TRUE(wr[0] + wr[1] == 3.0f, "sgeev eigenvalues sum to trace (3.0)");
    }
    TEST_CASE("sgees_");
    {
        char jobvs = 'V', sort = 'N';
        int n = 2, lda = 2, ldvs = 2, sdim = 0, info = -1;
        float a[4] = {3.0f, 0.0f, 0.0f, 4.0f};
        float wr[2] = {0.0f, 0.0f}, wi[2] = {0.0f, 0.0f};
        float vs[4] = {0.0f}, work_query[1];
        int bwork[2];
        int lwork = -1;

        sgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work_query, &lwork, bwork, &info);
        ASSERT_EQ_INT(info, 0, "sgees workspace query succeeds");

        lwork = (int)(work_query[0] > 64.0f ? work_query[0] : 64.0f);
        float *work = (float *)malloc((size_t)lwork * sizeof(float));
        ASSERT_TRUE(work != NULL, "sgees work allocation succeeds");

        if (work != NULL) {
            float a_run[4] = {3.0f, 0.0f, 0.0f, 4.0f};
            float wr_run[2] = {0.0f, 0.0f}, wi_run[2] = {0.0f, 0.0f};
            sgees_(&jobvs, &sort, NULL, &n, a_run, &lda, &sdim, wr_run, wi_run, vs, &ldvs, work, &lwork, bwork, &info);
            ASSERT_EQ_INT(info, 0, "sgees info is zero");
            ASSERT_TRUE(wr_run[0] + wr_run[1] == 7.0f, "sgees eigenvalues sum to trace (7.0)");
            free(work);
        }
    }

    TEST_CASE("cgeesx_");
    {
        char jobvs = 'N', sort = 'N', sense = 'N';
        int n = 1, lda = 1, ldvs = 1, sdim = 0, lwork = -1, info = -1, bwork[1] = {0};
        float _Complex a[1] = {__builtin_complex(1.0f, 0.0f)};
        float _Complex w[1] = {__builtin_complex(0.0f, 0.0f)};
        float _Complex vs[1] = {__builtin_complex(0.0f, 0.0f)};
        float _Complex work[1];
        float rconde = 0.0f, rcondv = 0.0f, rwork[1] = {0.0f};
        cgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, &rconde, &rcondv, work, &lwork, rwork,
                bwork, &info);
        ASSERT_EQ_INT(0, info, "cgeesx workspace query should succeed");
        ASSERT_TRUE(crealf(work[0]) > 0.0f, "cgeesx returns positive workspace recommendation");
    }
    TEST_CASE("zgeesx_");
    {
        char jobvs = 'N', sort = 'N', sense = 'N';
        int n = 1, lda = 1, ldvs = 1, sdim = 0, lwork = -1, info = -1, bwork[1] = {0};
        double _Complex a[1] = {__builtin_complex(1.0, 0.0)};
        double _Complex w[1] = {__builtin_complex(0.0, 0.0)};
        double _Complex vs[1] = {__builtin_complex(0.0, 0.0)};
        double _Complex work[1];
        double rconde = 0.0, rcondv = 0.0, rwork[1] = {0.0};
        zgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, &rconde, &rcondv, work, &lwork, rwork,
                bwork, &info);
        ASSERT_EQ_INT(0, info, "zgeesx workspace query should succeed");
        ASSERT_TRUE(creal(work[0]) > 0.0, "zgeesx returns positive workspace recommendation");
    }
}




// ---- GENERALIZED NON-SYMMETRIC EIGENVALUE TESTS ----

void test_gen_nosym_and_gsvd(void) {
    TEST_SUITE("Generalized Non-Symmetric Eigenvalue & SVD");
    
    TEST_CASE("sgges_");
    {
        int m = 2, n = 2;
        float A[4] = {1.0f, 0.0f, 0.0f, 2.0f}; // column-major
        float B[4] = {2.0f, 0.0f, 0.0f, 1.0f};
        int sdim;
        float alphar[2] = {0}, alphai[2] = {0}, beta[2] = {0};
        float VSL[4], VSR[4];
        float work[32];
        int lwork = 32;
        int bwork[2];
        int info = -1;
        char n_char = 'N';
        
        sgges_(&n_char, &n_char, &n_char, NULL, &n, A, &m, B, &m, &sdim, alphar, alphai, beta, VSL, &m, VSR, &m, work, &lwork, bwork, &info);
        
        ASSERT_EQ_INT(0, info, "sgges info should be 0");
        ASSERT_TRUE(alphar[0] != 0 || beta[0] != 0, "sgges eigenvalues should be computed");
    }

    TEST_CASE("sggev_");
    {
        int n = 2;
        float A[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float B[4] = {2.0f, 0.0f, 0.0f, 1.0f};
        float alphar[2] = {0}, alphai[2]= {0}, beta[2] = {0};
        float VL[4], VR[4];
        float work[32];
        int lwork = 32;
        int info = -1;
        char n_char = 'N';
        
        sggev_(&n_char, &n_char, &n, A, &n, B, &n, alphar, alphai, beta, VL, &n, VR, &n, work, &lwork, &info);
        
        ASSERT_EQ_INT(0, info, "sggev info should be 0");
        ASSERT_TRUE(beta[0] != 0.0f, "sggev eigenvalues should be computed");
    }

    TEST_CASE("sggsvd_");
    {
        int m = 2, n = 2, p = 2;
        int k=0, l=0;
        float A[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float B[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float alpha[2]={0}, beta[2]={0};
        float U[4], V[4], Q[4];
        float work[32];
        int iwork[4];
        int info = -1;
        char u_char = 'U', v_char = 'V', q_char = 'Q';
        
        sggsvd_(&u_char, &v_char, &q_char, &m, &n, &p, &k, &l, A, &m, B, &p, alpha, beta, U, &m, V, &p, Q, &n, work, iwork, &info);
        
        ASSERT_EQ_INT(0, info, "sggsvd info should be 0");
        ASSERT_TRUE(alpha[0] > 0.0f || beta[0] > 0.0f, "sggsvd singular values should be computed");
    }
    TEST_CASE("sggesx_");
    {
        char jobvsl = 'N', jobvsr = 'N', sort = 'N', sense = 'N';
        int n = 2, lda = 2, ldb = 2, sdim = 0, ldvsl = 1, ldvsr = 1;
        int lwork = -1, liwork = 1, info = -1;
        int iwork[1] = {0};
        int bwork[2] = {0};
        float A[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float B[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float alphar[2] = {0.0f}, alphai[2] = {0.0f}, beta[2] = {0.0f};
        float vsl[1] = {0.0f}, vsr[1] = {0.0f};
        float rconde[1] = {0.0f}, rcondv[1] = {0.0f};
        float work_query[1] = {0.0f};

        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, A, &lda, B, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work_query, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggesx workspace query succeeds");
        ASSERT_TRUE(work_query[0] >= 1.0f, "sggesx workspace query returns size");

        n = 0;
        lda = 1;
        ldb = 1;
        float work[1] = {0.0f};
        float A_run[1] = {0.0f};
        float B_run[1] = {0.0f};
        bwork[0] = 0;
        info = -1;
        lwork = 1;

        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, A_run, &lda, B_run, &ldb, &sdim, alphar, alphai, beta, vsl,
                &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggesx trivial call succeeds");
    }

    TEST_CASE("sggevx_");
    {
        char balanc = 'N', jobvl = 'N', jobvr = 'N', sense = 'N';
        int n = 2, lda = 2, ldb = 2, ldvl = 1, ldvr = 1;
        int ilo = 0, ihi = 0, lwork = -1, info = -1;
        int iwork[2] = {0};
        int bwork[2] = {0};
        float A[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float B[4] = {2.0f, 0.0f, 0.0f, 1.0f};
        float alphar[2] = {0.0f}, alphai[2] = {0.0f}, beta[2] = {0.0f};
        float vl[1] = {0.0f}, vr[1] = {0.0f};
        float lscale[2] = {0.0f}, rscale[2] = {0.0f};
        float abnrm = 0.0f, bbnrm = 0.0f;
        float rconde[2] = {0.0f}, rcondv[2] = {0.0f};
        float work_query[1] = {0.0f};

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, A, &lda, B, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo,
                &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work_query, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggevx workspace query succeeds");
        ASSERT_TRUE(work_query[0] >= 1.0f, "sggevx workspace query returns size");

        lwork = (int)work_query[0];
        if (lwork < 16) {
            lwork = 16;
        }
        float work[32] = {0.0f};
        float A_run[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float B_run[4] = {2.0f, 0.0f, 0.0f, 1.0f};

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, A_run, &lda, B_run, &ldb, alphar, alphai, beta, vl, &ldvl, vr,
                &ldvr, &ilo, &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggevx info should be 0");
        ASSERT_TRUE(beta[0] != 0.0f, "sggevx eigenvalues should be computed");
    }

}

void test_svd_support_drivers(void) {
    TEST_SUITE("SVD Support/Decomposition Driver Routines");

    TEST_CASE("sbdsdc_");
    {
        char uplo = 'U', compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        float d[2] = {3.0f, 1.0f};
        float e[1] = {0.0f};
        float u[1] = {0.0f}, vt[1] = {0.0f}, q[1] = {0.0f}, work[8] = {0.0f};
        int iq[1] = {0}, iwork[8] = {0};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sbdsdc info should be 0");
        ASSERT_EQ_FLT(d[0], 1.0f, 1e-6f, "sbdsdc smallest singular value is correct");
        ASSERT_EQ_FLT(d[1], 3.0f, 1e-6f, "sbdsdc largest singular value is correct");
    }

    TEST_CASE("dbdsdc_");
    {
        char uplo = 'U', compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        double d[2] = {3.0, 1.0};
        double e[1] = {0.0};
        double u[1] = {0.0}, vt[1] = {0.0}, q[1] = {0.0}, work[8] = {0.0};
        int iq[1] = {0}, iwork[8] = {0};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dbdsdc info should be 0");
        ASSERT_EQ_DBL(d[0], 1.0, 1e-12, "dbdsdc smallest singular value is correct");
        ASSERT_EQ_DBL(d[1], 3.0, 1e-12, "dbdsdc largest singular value is correct");
    }

    TEST_CASE("cbdsdc_");
    {
        char uplo = 'U', compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        float d[2] = {3.0f, 1.0f};
        float e[1] = {0.0f};
        float _Complex u[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex vt[1] = {0.0f + 0.0f * _Complex_I};
        float q[1] = {0.0f}, work[8] = {0.0f};
        int iq[1] = {0}, iwork[8] = {0};

        cbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "cbdsdc info should be 0");
        ASSERT_EQ_FLT(d[0], 1.0f, 1e-6f, "cbdsdc smallest singular value is correct");
        ASSERT_EQ_FLT(d[1], 3.0f, 1e-6f, "cbdsdc largest singular value is correct");
    }

    TEST_CASE("zbdsdc_");
    {
        char uplo = 'U', compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        double d[2] = {3.0, 1.0};
        double e[1] = {0.0};
        double _Complex u[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex vt[1] = {0.0 + 0.0 * _Complex_I};
        double q[1] = {0.0}, work[8] = {0.0};
        int iq[1] = {0}, iwork[8] = {0};

        zbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "zbdsdc info should be 0");
        ASSERT_EQ_DBL(d[0], 1.0, 1e-12, "zbdsdc smallest singular value is correct");
        ASSERT_EQ_DBL(d[1], 3.0, 1e-12, "zbdsdc largest singular value is correct");
    }

    TEST_CASE("ssytd2_ / shetd2_");
    {
        char uplo = 'L';
        int n = 2, lda = 2, info = -1;
        float a_sym[4] = {1.0f, 0.0f, 0.0f, 3.0f};
        float d_sym[2] = {0.0f}, e_sym[1] = {1.0f}, tau_sym[1] = {0.0f};
        float a_herm[4] = {2.0f, 0.0f, 0.0f, 4.0f};
        float d_herm[2] = {0.0f}, e_herm[1] = {1.0f}, tau_herm[1] = {0.0f};

        ssytd2_(&uplo, &n, a_sym, &lda, d_sym, e_sym, tau_sym, &info);
        ASSERT_EQ_INT(0, info, "ssytd2 info should be 0");
        ASSERT_EQ_FLT(d_sym[0], 1.0f, 1e-6f, "ssytd2 first diagonal is correct");
        ASSERT_EQ_FLT(d_sym[1], 3.0f, 1e-6f, "ssytd2 second diagonal is correct");
        ASSERT_EQ_FLT(e_sym[0], 0.0f, 1e-6f, "ssytd2 off-diagonal is zero for diagonal input");

        info = -1;
        shetd2_(&uplo, &n, a_herm, &lda, d_herm, e_herm, tau_herm, &info);
        ASSERT_EQ_INT(0, info, "shetd2 info should be 0");
        ASSERT_EQ_FLT(d_herm[0], 2.0f, 1e-6f, "shetd2 first diagonal is correct");
        ASSERT_EQ_FLT(d_herm[1], 4.0f, 1e-6f, "shetd2 second diagonal is correct");
        ASSERT_EQ_FLT(e_herm[0], 0.0f, 1e-6f, "shetd2 off-diagonal is zero for diagonal input");
    }
}
int main(void) {
    reset_test_stats();
    test_lin_solvers();
    test_least_squares();
    test_eigenvalue();
    test_svd();
    test_generalized_eigenvalue();
    test_nonsym_eigenvalue();
    test_gen_nosym_and_gsvd();
    test_svd_support_drivers();
    print_test_summary("LAPACK Drivers");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
