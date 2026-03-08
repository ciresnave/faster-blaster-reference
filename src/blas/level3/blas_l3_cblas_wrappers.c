/**
 * @file blas_l3_cblas_wrappers.c
 * @brief Standard CBLAS wrappers for BLAS Level 3 operations
 *
 * All functions take int Order (101=RowMajor, 102=ColMajor) as first param.
 * CBLAS int enums are used for Trans/Uplo/Diag/Side (not char).
 * RowMajor→ColMajor dispatch is performed before forwarding to _ref functions.
 */

#include <blas_reference.h>
#include <blas_complex.h>

/* --- Conversion helpers (int enum → char for _ref functions) --- */
static inline char cv_trans(int t) {
    if (t == 112)
        return 'T';
    if (t == 113)
        return 'C';
    return 'N';
}
static inline char cv_uplo(int u) {
    return (u == 121) ? 'U' : 'L';
}
static inline char cv_diag(int d) {
    return (d == 131) ? 'N' : 'U';
}
static inline char cv_side(int s) {
    return (s == 141) ? 'L' : 'R';
}
/* Flip helpers for RowMajor→ColMajor */
static inline char fl_trans(char t) {
    if (t == 'N' || t == 'n')
        return 'T';
    if (t == 'T' || t == 't')
        return 'N';
    return t;
}
static inline char fl_trans_h(char t) {
    if (t == 'N' || t == 'n')
        return 'C';
    if (t == 'C' || t == 'c')
        return 'N';
    return t;
}
static inline char fl_uplo(char u) {
    return (u == 'U' || u == 'u') ? 'L' : 'U';
}
static inline char fl_side(char s) {
    return (s == 'L' || s == 'l') ? 'R' : 'L';
}
#define ROW_MAJOR 101

/* ============================================================================
   GEMM: General Matrix-Matrix Multiply
   RowMajor: swap A↔B, swap TransA↔TransB, swap M↔N
   ============================================================================ */

FBR_EXPORT void cblas_sgemm(int Order, int TransA, int TransB, int M, int N, int K, float alpha, const float *A,
                            int lda, const float *B, int ldb, float beta, float *C, int ldc) {
    char ta = cv_trans(TransA);
    char tb = cv_trans(TransB);
    if (Order == ROW_MAJOR)
        sgemm_ref(tb, ta, N, M, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        sgemm_ref(ta, tb, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_dgemm(int Order, int TransA, int TransB, int M, int N, int K, double alpha, const double *A,
                            int lda, const double *B, int ldb, double beta, double *C, int ldc) {
    char ta = cv_trans(TransA);
    char tb = cv_trans(TransB);
    if (Order == ROW_MAJOR)
        dgemm_ref(tb, ta, N, M, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        dgemm_ref(ta, tb, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_cgemm(int Order, int TransA, int TransB, int M, int N, int K, float_complex alpha,
                            const float_complex *A, int lda, const float_complex *B, int ldb, float_complex beta,
                            float_complex *C, int ldc) {
    char ta = cv_trans(TransA);
    char tb = cv_trans(TransB);
    if (Order == ROW_MAJOR)
        cgemm_ref(tb, ta, N, M, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        cgemm_ref(ta, tb, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_zgemm(int Order, int TransA, int TransB, int M, int N, int K, double_complex alpha,
                            const double_complex *A, int lda, const double_complex *B, int ldb, double_complex beta,
                            double_complex *C, int ldc) {
    char ta = cv_trans(TransA);
    char tb = cv_trans(TransB);
    if (Order == ROW_MAJOR)
        zgemm_ref(tb, ta, N, M, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        zgemm_ref(ta, tb, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

/* ============================================================================
   SYMM: Symmetric Matrix Multiply
   RowMajor: flip side, flip uplo, swap M↔N
   ============================================================================ */

FBR_EXPORT void cblas_ssymm(int Order, int Side, int Uplo, int M, int N, float alpha, const float *A, int lda,
                            const float *B, int ldb, float beta, float *C, int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        ssymm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        ssymm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_dsymm(int Order, int Side, int Uplo, int M, int N, double alpha, const double *A, int lda,
                            const double *B, int ldb, double beta, double *C, int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        dsymm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        dsymm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_csymm(int Order, int Side, int Uplo, int M, int N, float_complex alpha, const float_complex *A,
                            int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        csymm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        csymm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_zsymm(int Order, int Side, int Uplo, int M, int N, double_complex alpha, const double_complex *A,
                            int lda, const double_complex *B, int ldb, double_complex beta, double_complex *C,
                            int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        zsymm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        zsymm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

/* ============================================================================
   HEMM: Hermitian Matrix Multiply (complex only)
   RowMajor: flip side, flip uplo, swap M↔N
   ============================================================================ */

FBR_EXPORT void cblas_chemm(int Order, int Side, int Uplo, int M, int N, float_complex alpha, const float_complex *A,
                            int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        chemm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        chemm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_zhemm(int Order, int Side, int Uplo, int M, int N, double_complex alpha, const double_complex *A,
                            int lda, const double_complex *B, int ldb, double_complex beta, double_complex *C,
                            int ldc) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        zhemm_ref(fl_side(s), fl_uplo(u), N, M, alpha, A, lda, B, ldb, beta, C, ldc);
    else
        zhemm_ref(s, u, M, N, alpha, A, lda, B, ldb, beta, C, ldc);
}

/* ============================================================================
   SYRK: Symmetric Rank-k Update
   RowMajor: flip uplo, flip trans (N↔T)
   ============================================================================ */

FBR_EXPORT void cblas_ssyrk(int Order, int Uplo, int Trans, int N, int K, float alpha, const float *A, int lda,
                            float beta, float *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        ssyrk_ref(fl_uplo(u), fl_trans(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        ssyrk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

FBR_EXPORT void cblas_dsyrk(int Order, int Uplo, int Trans, int N, int K, double alpha, const double *A, int lda,
                            double beta, double *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        dsyrk_ref(fl_uplo(u), fl_trans(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        dsyrk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

FBR_EXPORT void cblas_csyrk(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                            int lda, float_complex beta, float_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        csyrk_ref(fl_uplo(u), fl_trans(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        csyrk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

FBR_EXPORT void cblas_zsyrk(int Order, int Uplo, int Trans, int N, int K, double_complex alpha, const double_complex *A,
                            int lda, double_complex beta, double_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        zsyrk_ref(fl_uplo(u), fl_trans(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        zsyrk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

/* ============================================================================
   HERK: Hermitian Rank-k Update (complex only; alpha/beta are real)
   RowMajor: flip uplo, flip trans (N↔C for Hermitian)
   ============================================================================ */

FBR_EXPORT void cblas_cherk(int Order, int Uplo, int Trans, int N, int K, float alpha, const float_complex *A, int lda,
                            float beta, float_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        cherk_ref(fl_uplo(u), fl_trans_h(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        cherk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

FBR_EXPORT void cblas_zherk(int Order, int Uplo, int Trans, int N, int K, double alpha, const double_complex *A,
                            int lda, double beta, double_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        zherk_ref(fl_uplo(u), fl_trans_h(t), N, K, alpha, A, lda, beta, C, ldc);
    else
        zherk_ref(u, t, N, K, alpha, A, lda, beta, C, ldc);
}

/* ============================================================================
   SYR2K: Symmetric Rank-2k Update
   RowMajor: flip uplo, flip trans, swap A↔B
   ============================================================================ */

FBR_EXPORT void cblas_ssyr2k(int Order, int Uplo, int Trans, int N, int K, float alpha, const float *A, int lda,
                             const float *B, int ldb, float beta, float *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        ssyr2k_ref(fl_uplo(u), fl_trans(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        ssyr2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_dsyr2k(int Order, int Uplo, int Trans, int N, int K, double alpha, const double *A, int lda,
                             const double *B, int ldb, double beta, double *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        dsyr2k_ref(fl_uplo(u), fl_trans(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        dsyr2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_csyr2k(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                             int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        csyr2k_ref(fl_uplo(u), fl_trans(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        csyr2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_zsyr2k(int Order, int Uplo, int Trans, int N, int K, double_complex alpha,
                             const double_complex *A, int lda, const double_complex *B, int ldb, double_complex beta,
                             double_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        zsyr2k_ref(fl_uplo(u), fl_trans(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        zsyr2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

/* ============================================================================
   HER2K: Hermitian Rank-2k Update (complex only; beta is real)
   RowMajor: flip uplo, flip trans (N↔C), swap A↔B
   ============================================================================ */

FBR_EXPORT void cblas_cher2k(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                             int lda, const float_complex *B, int ldb, float beta, float_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        cher2k_ref(fl_uplo(u), fl_trans_h(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        cher2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

FBR_EXPORT void cblas_zher2k(int Order, int Uplo, int Trans, int N, int K, double_complex alpha,
                             const double_complex *A, int lda, const double_complex *B, int ldb, double beta,
                             double_complex *C, int ldc) {
    char u = cv_uplo(Uplo);
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        zher2k_ref(fl_uplo(u), fl_trans_h(t), N, K, alpha, B, ldb, A, lda, beta, C, ldc);
    else
        zher2k_ref(u, t, N, K, alpha, A, lda, B, ldb, beta, C, ldc);
}

/* ============================================================================
   TRMM: Triangular Matrix Multiply
   RowMajor: flip side, flip uplo, flip trans, swap M↔N
   ============================================================================ */

FBR_EXPORT void cblas_strmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float alpha,
                            const float *A, int lda, float *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        strmm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        strmm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_dtrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double alpha,
                            const double *A, int lda, double *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        dtrmm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        dtrmm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_ctrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float_complex alpha,
                            const float_complex *A, int lda, float_complex *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        ctrmm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        ctrmm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_ztrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double_complex alpha,
                            const double_complex *A, int lda, double_complex *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        ztrmm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        ztrmm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

/* ============================================================================
   TRSM: Triangular Matrix Solve
   RowMajor: flip side, flip uplo, flip trans, swap M↔N
   ============================================================================ */

FBR_EXPORT void cblas_strsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float alpha,
                            const float *A, int lda, float *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        strsm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        strsm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_dtrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double alpha,
                            const double *A, int lda, double *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        dtrsm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        dtrsm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_ctrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float_complex alpha,
                            const float_complex *A, int lda, float_complex *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        ctrsm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        ctrsm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}

FBR_EXPORT void cblas_ztrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double_complex alpha,
                            const double_complex *A, int lda, double_complex *B, int ldb) {
    char s = cv_side(Side);
    char u = cv_uplo(Uplo);
    char t = cv_trans(TransA);
    char d = cv_diag(Diag);
    if (Order == ROW_MAJOR)
        ztrsm_ref(fl_side(s), fl_uplo(u), fl_trans(t), d, N, M, alpha, A, lda, B, ldb);
    else
        ztrsm_ref(s, u, t, d, M, N, alpha, A, lda, B, ldb);
}
