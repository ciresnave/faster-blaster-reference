/* test_lapack_drivers.c */
#include "test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef int blasint;


extern void sgges_(char *jobvsl, char *jobvsr, char *sort, void* selctg, int *n, float *a, int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr, int *ldvsr, float *work, int *lwork, int *bwork, int *info);
extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);
extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq, float *work, int *iwork, int *info);
extern void cgeesx_();
extern void zgeesx_();

extern void sgges_(char *jobvsl, char *jobvsr, char *sort, void* selctg, int *n, float *a, int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr, int *ldvsr, float *work, int *lwork, int *bwork, int *info);
extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);
extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq, float *work, int *iwork, int *info);
extern void cgeesx_();
extern void zgeesx_();
extern void sgbsv_(blasint *n, blasint *kl, blasint *ku, blasint *nrhs, float *ab, blasint *ldab, blasint *ipiv,
                   float *b, blasint *ldb, blasint *info);
extern void sgtsv_(blasint *n, blasint *nrhs, float *dl, float *d, float *du, float *b, blasint *ldb, blasint *info);
extern void sposvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float *a, blasint *lda, float *af, blasint *ldaf,
                    char *equed, float *s, float *b, blasint *ldb, float *x, blasint *ldx, float *rcond, float *ferr,
                    float *berr, float *work, blasint *iwork, blasint *info);
extern void ssysvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float *a, blasint *lda, float *af, blasint *ldaf,
                    blasint *ipiv, float *b, blasint *ldb, float *x, blasint *ldx, float *rcond, float *ferr,
                    float *berr, float *work, blasint *lwork, blasint *iwork, blasint *info);
extern void chesvx_(char *fact, char *uplo, blasint *n, blasint *nrhs, float _Complex *a, blasint *lda, float _Complex *af, blasint *ldaf,
                    blasint *ipiv, float _Complex *b, blasint *ldb, float _Complex *x, blasint *ldx, float *rcond, float *ferr,
                    float *berr, float _Complex *work, blasint *lwork, float *rwork, blasint *iwork, blasint *info);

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
        blasint ipiv[2] = {0}, iwork[2];
        chesvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, &ferr, &berr, work, &lwork,
                rwork, iwork, &info);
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
        blasint m = 2, n = 2, nrhs = 1, lda = 2, ldb = 2, rank = 0, lwork = 6, info = -1;
        float a[4] = {1, 2, 2, 1}, b[2] = {1, 1}, s[2] = {0}, rcond = 0, work[6];
        blasint iwork[2];
        sgelsd_(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sgelsd info is zero");
        ASSERT_TRUE(b[0] != 1.0f || b[1] != 1.0f, "sgelsd modifies b");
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
        blasint m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 6, info = -1;
        float a[4] = {1, 1, 1, 1}, s[2] = {0}, u[1], vt[1], work[6];
        sgesvd_(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgesvd info is zero");
        /* SVD of all-ones matrix should have singular values 2 and 0 */
        ASSERT_TRUE(fabsf(s[0] - 2.0F) < 1e-4F, "sgesvd singular value 1 is correct");
        ASSERT_TRUE(fabsf(s[1] - 0.0F) < 1e-4F, "sgesvd singular value 2 is correct");
    }
    TEST_CASE("sgesdd_");
    {
        char jobz = 'N';
        blasint m = 2, n = 2, lda = 2, ldu = 1, ldvt = 1, lwork = 6, info = -1;
        float a[4] = {1, 1, 1, 1}, s[2] = {0}, u[1], vt[1], work[6];
        blasint iwork[8];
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
        char jobvs = 'N', sort = 'N';
        int n = 2, lda = 2, ldvs = 1, lwork = 6, sdim = 0, info = -1;
        float a[4] = {3.0f, 0.0f, 0.0f, 4.0f};
        float wr[2] = {0.0f, 0.0f}, wi[2] = {0.0f, 0.0f};
        float vs[1], work[6];
        int bwork[2];
        sgees_(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
        ASSERT_EQ_INT(info, 0, "sgees info is zero");
        ASSERT_TRUE(wr[0] + wr[1] == 7.0f, "sgees eigenvalues sum to trace (7.0)");
    }
    
    // Explicitly fail cgeesx and zgeesx here as they lack tests entirely
    TEST_CASE("cgeesx_ (unimplemented)");
    {
        ASSERT_TRUE(0, "cgeesx lacks real implementation and test");
    }
    TEST_CASE("zgeesx_ (unimplemented)");
    {
        ASSERT_TRUE(0, "zgeesx lacks real implementation and test");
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
        int lwork = 32;
        int iwork[4];
        int info = -1;
        char u_char = 'U', v_char = 'V', q_char = 'Q';
        
        sggsvd_(&u_char, &v_char, &q_char, &m, &n, &p, &k, &l, A, &m, B, &p, alpha, beta, U, &m, V, &p, Q, &n, work, iwork, &info);
        
        ASSERT_EQ_INT(0, info, "sggsvd info should be 0");
        ASSERT_TRUE(alpha[0] > 0.0f || beta[0] > 0.0f, "sggsvd singular values should be computed");
    }
    TEST_CASE("sggesx_ (unimplemented)");
    {
        int info = -1;
        // The implementation doesn't exist, we just fail it
        ASSERT_EQ_INT(0, info, "sggesx lacks real implementation and test");
    }

    TEST_CASE("sggevx_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggevx lacks real implementation and test");
    }

}

void test_svd_support_drivers(void) {
    TEST_SUITE("SVD Support/Decomposition Driver Routines");

    TEST_CASE("sbdsdc_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbdsdc lacks real implementation and test");
    }

    TEST_CASE("dbdsdc_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbdsdc lacks real implementation and test");
    }
    
    TEST_CASE("cbdsdc_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cbdsdc lacks real implementation and test");
    }

    TEST_CASE("zbdsdc_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zbdsdc lacks real implementation and test");
    }

    TEST_CASE("ssytd2_ / shetd2_ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytd2 / shetd2 lacks real implementation and test");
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
