#include "../test_common.h"

#include <math.h>
#include <string.h>

typedef struct {
    float r;
    float i;
} lapack_c32_t;

typedef struct {
    double r;
    double i;
} lapack_c64_t;

extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl,
                   int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);
extern void dgeev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *wr, double *wi, double *vl,
                   int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);
extern void cgeev_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w,
                   float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork,
                   float *rwork, int *info);
extern void zgeev_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w,
                   double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work,
                   int *lwork, double *rwork, int *info);

extern void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar,
                   float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork,
                   int *info);
extern void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb, double *alphar,
                   double *alphai, double *beta, double *vl, int *ldvl, double *vr, int *ldvr, double *work,
                   int *lwork, int *info);
extern void cggev_(char *jobvl, char *jobvr, int *n, lapack_c32_t *a, int *lda, lapack_c32_t *b, int *ldb,
                   lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl, int *ldvl, lapack_c32_t *vr,
                   int *ldvr, lapack_c32_t *work, int *lwork, float *rwork, int *info);
extern void zggev_(char *jobvl, char *jobvr, int *n, lapack_c64_t *a, int *lda, lapack_c64_t *b, int *ldb,
                   lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl, int *ldvl, lapack_c64_t *vr,
                   int *ldvr, lapack_c64_t *work, int *lwork, double *rwork, int *info);

extern void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda, float *b,
                    int *ldb, float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr,
                    int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm,
                    float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *bwork, int *info);
extern void dggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, const int *n,
                    double *a, const int *lda, double *b, const int *ldb, double *alphar, double *alphai,
                    double *beta, double *vl, const int *ldvl, double *vr, const int *ldvr, int *ilo, int *ihi,
                    double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde,
                    double *rcondv, double *work, const int *lwork, int *iwork, int *bwork, int *info);
extern void cggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, lapack_c32_t *a, int *lda,
                    lapack_c32_t *b, int *ldb, lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl,
                    int *ldvl, lapack_c32_t *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale,
                    float *abnrm, float *bbnrm, float *rconde, float *rcondv, lapack_c32_t *work, int *lwork,
                    float *rwork, int *iwork, int *bwork, int *info);
extern void zggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, lapack_c64_t *a, int *lda,
                    lapack_c64_t *b, int *ldb, lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl,
                    int *ldvl, lapack_c64_t *vr, int *ldvr, int *ilo, int *ihi, double *lscale, double *rscale,
                    double *abnrm, double *bbnrm, double *rconde, double *rcondv, lapack_c64_t *work,
                    int *lwork, double *rwork, int *iwork, int *bwork, int *info);

extern void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                    float *z, int *ldz, float *work, int *lwork, int *info);
extern void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr,
                    double *wi, double *z, int *ldz, double *work, int *lwork, int *info);
extern void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                    float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);
extern void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                    double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                    int *info);

extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b,
                    int *ldb, double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void chegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);
extern void zhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);

extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);
extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                    double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
extern void chegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *iwork, int *ifail, int *info);
extern void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    int *lwork, double *rwork, int *iwork, int *ifail, int *info);

extern void psgeev_(const char *jobvl, const char *jobvr, int *n, float *a, int *ia, int *ja, int *desca, float *wr,
                    float *wi, float *vl, int *ivl, int *jvl, int *descvl, float *vr, int *ivr, int *jvr,
                    int *descvr, float *work, int *lwork, int *info);
extern void pdgeev_(const char *jobvl, const char *jobvr, int *n, double *a, int *ia, int *ja, int *desca,
                    double *wr, double *wi, double *vl, int *ivl, int *jvl, int *descvl, double *vr, int *ivr,
                    int *jvr, int *descvr, double *work, int *lwork, int *info);
extern void pcgeev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *w, float _Complex *vl, int *ivl, int *jvl, int *descvl, float _Complex *vr,
                    int *ivr, int *jvr, int *descvr, float _Complex *work, int *lwork, float *rwork, int *info);
extern void pzgeev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *ia, int *ja,
                    int *desca, double _Complex *w, double _Complex *vl, int *ivl, int *jvl, int *descvl,
                    double _Complex *vr, int *ivr, int *jvr, int *descvr, double _Complex *work, int *lwork,
                    double *rwork, int *info);

extern void psggev_(const char *jobvl, const char *jobvr, int *n, float *a, int *ia, int *ja, int *desca, float *b,
                    int *ib, int *jb, int *descb, float *alphar, float *alphai, float *beta, float *vl, int *ilvl,
                    int *jvl, int *descvl, float *vr, int *ilvr, int *jvr, int *descvr, float *work, int *lwork,
                    int *info);
extern void pdggev_(const char *jobvl, const char *jobvr, int *n, double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb, double *alphar, double *alphai, double *beta,
                    double *vl, int *ilvl, int *jvl, int *descvl, double *vr, int *ilvr, int *jvr, int *descvr,
                    double *work, int *lwork, int *info);
extern void pcggev_(const char *jobvl, const char *jobvr, int *n, lapack_c32_t *a, int *ia, int *ja, int *desca,
                    lapack_c32_t *b, int *ib, int *jb, int *descb, lapack_c32_t *alpha, lapack_c32_t *beta,
                    lapack_c32_t *vl, int *ilvl, int *jvl, int *descvl, lapack_c32_t *vr, int *ilvr, int *jvr,
                    int *descvr, lapack_c32_t *work, int *lwork, float *rwork, int *info);
extern void pzggev_(const char *jobvl, const char *jobvr, int *n, lapack_c64_t *a, int *ia, int *ja,
                    int *desca, lapack_c64_t *b, int *ib, int *jb, int *descb, lapack_c64_t *alpha,
                    lapack_c64_t *beta, lapack_c64_t *vl, int *ilvl, int *jvl, int *descvl,
                    lapack_c64_t *vr, int *ilvr, int *jvr, int *descvr, lapack_c64_t *work, int *lwork,
                    double *rwork, int *info);

extern void psggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a,
                     int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *alphar,
                     float *alphai, float *beta, float *vl, int *ilvl, int *jvl, int *descvl, float *vr, int *ilvr,
                     int *jvr, int *descvr, int *ilo, int *ihi, float *lscale, float *rscale, float *abnrm,
                     float *bbnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *bwork,
                     int *info);
extern void pdggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb,
                     double *alphar, double *alphai, double *beta, double *vl, int *ilvl, int *jvl, int *descvl,
                     double *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, double *lscale,
                     double *rscale, double *abnrm, double *bbnrm, double *rconde, double *rcondv, double *work,
                     int *lwork, int *iwork, int *bwork, int *info);
extern void pcggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     lapack_c32_t *a, int *ia, int *ja, int *desca, lapack_c32_t *b, int *ib, int *jb,
                     int *descb, lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl, int *ilvl,
                     int *jvl, int *descvl, lapack_c32_t *vr, int *ilvr, int *jvr, int *descvr, int *ilo,
                     int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde,
                     float *rcondv, lapack_c32_t *work, int *lwork, float *rwork, int *iwork, int *bwork,
                     int *info);
extern void pzggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     lapack_c64_t *a, int *ia, int *ja, int *desca, lapack_c64_t *b, int *ib, int *jb,
                     int *descb, lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl, int *ilvl,
                     int *jvl, int *descvl, lapack_c64_t *vr, int *ilvr, int *jvr, int *descvr, int *ilo,
                     int *ihi, double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde,
                     double *rcondv, lapack_c64_t *work, int *lwork, double *rwork, int *iwork, int *bwork,
                     int *info);

extern void pshseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, float *h, int *ih, int *jh,
                     int *desch, float *wr, float *wi, float *z, int *iz, int *jz, int *descz, float *work,
                     int *lwork, int *info);
extern void pdhseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, double *h, int *ih, int *jh,
                     int *desch, double *wr, double *wi, double *z, int *iz, int *jz, int *descz, double *work,
                     int *lwork, int *info);
extern void pchseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ih,
                     int *jh, int *desch, float _Complex *w, float _Complex *z, int *iz, int *jz, int *descz,
                     float _Complex *work, int *lwork, int *info);
extern void pzhseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ih,
                     int *jh, int *desch, double _Complex *w, double _Complex *z, int *iz, int *jz, int *descz,
                     double _Complex *work, int *lwork, int *info);

extern void pssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja,
                     int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *z, int *iz, int *jz,
                     int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pdsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja,
                     int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *z, int *iz, int *jz,
                     int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pchegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                     int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *z,
                     int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                     int *iwork, int *liwork, int *info);
extern void pzhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                     int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *z,
                     int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                     int *iwork, int *liwork, int *info);

extern void pssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia,
                     int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *vl, float *vu, int *il,
                     int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz,
                     int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                     float *gap, int *info);
extern void pdsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia,
                     int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *vl, double *vu, int *il,
                     int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz,
                     int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail,
                     int *iclustr, double *gap, int *info);
extern void pchegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *vl,
                     float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *iz,
                     int *jz, int *descz, float *orfac, float _Complex *work, int *lwork, float *rwork,
                     int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
extern void pzhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                     int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *vl,
                     double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *iz,
                     int *jz, int *descz, double *orfac, double _Complex *work, int *lwork, double *rwork,
                     int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);

static float _Complex c32(float real_part, float imag_part) {
    float _Complex value;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double _Complex c64(double real_part, double imag_part) {
    double _Complex value;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static lapack_c32_t lc32(float real_part, float imag_part) {
    lapack_c32_t value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static lapack_c64_t lc64(double real_part, double imag_part) {
    lapack_c64_t value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void fill_desc(int *desc, int seed) {
    int index;

    for (index = 0; index < 9; ++index) {
        desc[index] = seed + (index * 3);
    }
}

static void assert_f32_array_eq(const float *actual, const float *expected, int length, float tol, const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, message);
    }
}

static void assert_f64_array_eq(const double *actual, const double *expected, int length, double tol, const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_TRUE(fabs(actual[index] - expected[index]) <= tol, message);
    }
}

static void assert_c32_array_eq(const float _Complex *actual, const float _Complex *expected, int length, float tol,
                                const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char real_message[128];
        char imag_message[128];

        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_EQ_FLT(__real__ actual[index], __real__ expected[index], tol, real_message);
        ASSERT_EQ_FLT(__imag__ actual[index], __imag__ expected[index], tol, imag_message);
    }
}

static void assert_c64_array_eq(const double _Complex *actual, const double _Complex *expected, int length, double tol,
                                const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char real_message[128];
        char imag_message[128];

        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_TRUE(fabs((double)(__real__ actual[index] - __real__ expected[index])) <= tol, real_message);
        ASSERT_TRUE(fabs((double)(__imag__ actual[index] - __imag__ expected[index])) <= tol, imag_message);
    }
}

static void assert_lc32_array_eq(const lapack_c32_t *actual, const lapack_c32_t *expected, int length, float tol,
                                 const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char real_message[128];
        char imag_message[128];

        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_EQ_FLT(actual[index].r, expected[index].r, tol, real_message);
        ASSERT_EQ_FLT(actual[index].i, expected[index].i, tol, imag_message);
    }
}

static void assert_lc64_array_eq(const lapack_c64_t *actual, const lapack_c64_t *expected, int length, double tol,
                                 const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char real_message[128];
        char imag_message[128];

        snprintf(real_message, sizeof(real_message), "%s[%d].real", label, index);
        snprintf(imag_message, sizeof(imag_message), "%s[%d].imag", label, index);
        ASSERT_TRUE(fabs(actual[index].r - expected[index].r) <= tol, real_message);
        ASSERT_TRUE(fabs(actual[index].i - expected[index].i) <= tol, imag_message);
    }
}

static void assert_i32_array_eq(const int *actual, const int *expected, int length, const char *label) {
    int index;

    for (index = 0; index < length; ++index) {
        char message[128];

        snprintf(message, sizeof(message), "%s[%d]", label, index);
        ASSERT_EQ_INT(actual[index], expected[index], message);
    }
}

static void test_pgeev_family(void) {
    TEST_CASE("p?geev matches the underlying eigenvalue drivers");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 3;
        int ja = 5;
        int ivl = 7;
        int jvl = 9;
        int ivr = 11;
        int jvr = 13;
        int desca[9];
        int descvl[9];
        int descvr[9];
        float direct_a[4] = {2.0F, 0.0F, 1.0F, 5.0F};
        float wrapper_a[4];
        float direct_wr[2] = {0.0F, 0.0F};
        float direct_wi[2] = {0.0F, 0.0F};
        float wrapper_wr[2] = {0.0F, 0.0F};
        float wrapper_wi[2] = {0.0F, 0.0F};
        float direct_vl[4] = {0.0F};
        float direct_vr[4] = {0.0F};
        float wrapper_vl[4] = {0.0F};
        float wrapper_vr[4] = {0.0F};
        float direct_work[64] = {0.0F};
        float wrapper_work[64] = {0.0F};

        fill_desc(desca, 100);
        fill_desc(descvl, 200);
        fill_desc(descvr, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        sgeev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_wr, direct_wi, direct_vl, &ldvl, direct_vr, &ldvr,
               direct_work, &lwork, &info_direct);
        psgeev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_wr, wrapper_wi, wrapper_vl, &ivl, &jvl,
                descvl, wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "psgeev info");
        assert_f32_array_eq(wrapper_a, direct_a, 4, 1.0e-6F, "psgeev a");
        assert_f32_array_eq(wrapper_wr, direct_wr, 2, 1.0e-6F, "psgeev wr");
        assert_f32_array_eq(wrapper_wi, direct_wi, 2, 1.0e-6F, "psgeev wi");
        assert_f32_array_eq(wrapper_vl, direct_vl, 4, 1.0e-6F, "psgeev vl");
        assert_f32_array_eq(wrapper_vr, direct_vr, 4, 1.0e-6F, "psgeev vr");
    }

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 2;
        int ja = 4;
        int ivl = 6;
        int jvl = 8;
        int ivr = 10;
        int jvr = 12;
        int desca[9];
        int descvl[9];
        int descvr[9];
        double direct_a[4] = {2.0, 0.0, 1.0, 5.0};
        double wrapper_a[4];
        double direct_wr[2] = {0.0, 0.0};
        double direct_wi[2] = {0.0, 0.0};
        double wrapper_wr[2] = {0.0, 0.0};
        double wrapper_wi[2] = {0.0, 0.0};
        double direct_vl[4] = {0.0};
        double direct_vr[4] = {0.0};
        double wrapper_vl[4] = {0.0};
        double wrapper_vr[4] = {0.0};
        double direct_work[64] = {0.0};
        double wrapper_work[64] = {0.0};

        fill_desc(desca, 400);
        fill_desc(descvl, 500);
        fill_desc(descvr, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        dgeev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_wr, direct_wi, direct_vl, &ldvl, direct_vr, &ldvr,
               direct_work, &lwork, &info_direct);
        pdgeev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_wr, wrapper_wi, wrapper_vl, &ivl, &jvl,
                descvl, wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdgeev info");
        assert_f64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pdgeev a");
        assert_f64_array_eq(wrapper_wr, direct_wr, 2, 1.0e-12, "pdgeev wr");
        assert_f64_array_eq(wrapper_wi, direct_wi, 2, 1.0e-12, "pdgeev wi");
        assert_f64_array_eq(wrapper_vl, direct_vl, 4, 1.0e-12, "pdgeev vl");
        assert_f64_array_eq(wrapper_vr, direct_vr, 4, 1.0e-12, "pdgeev vr");
    }

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 4;
        int ja = 6;
        int ivl = 8;
        int jvl = 10;
        int ivr = 12;
        int jvr = 14;
        int desca[9];
        int descvl[9];
        int descvr[9];
        float _Complex direct_a[4] = {c32(2.0F, 1.0F), c32(0.0F, 0.0F), c32(1.0F, -2.0F), c32(-3.0F, 4.0F)};
        float _Complex wrapper_a[4];
        float _Complex direct_w[2] = {0};
        float _Complex wrapper_w[2] = {0};
        float _Complex direct_vl[4] = {0};
        float _Complex direct_vr[4] = {0};
        float _Complex wrapper_vl[4] = {0};
        float _Complex wrapper_vr[4] = {0};
        float _Complex direct_work[64] = {0};
        float _Complex wrapper_work[64] = {0};
        float direct_rwork[8] = {0.0F};
        float wrapper_rwork[8] = {0.0F};

        fill_desc(desca, 700);
        fill_desc(descvl, 800);
        fill_desc(descvr, 900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        cgeev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr, direct_work,
               &lwork, direct_rwork, &info_direct);
        pcgeev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pcgeev info");
        assert_c32_array_eq(wrapper_a, direct_a, 4, 1.0e-5F, "pcgeev a");
        assert_c32_array_eq(wrapper_w, direct_w, 2, 1.0e-5F, "pcgeev w");
        assert_c32_array_eq(wrapper_vl, direct_vl, 4, 1.0e-5F, "pcgeev vl");
        assert_c32_array_eq(wrapper_vr, direct_vr, 4, 1.0e-5F, "pcgeev vr");
    }

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 7;
        int ivl = 9;
        int jvl = 11;
        int ivr = 13;
        int jvr = 15;
        int desca[9];
        int descvl[9];
        int descvr[9];
        double _Complex direct_a[4] = {c64(2.0, 1.0), c64(0.0, 0.0), c64(1.0, -2.0), c64(-3.0, 4.0)};
        double _Complex wrapper_a[4];
        double _Complex direct_w[2] = {0};
        double _Complex wrapper_w[2] = {0};
        double _Complex direct_vl[4] = {0};
        double _Complex direct_vr[4] = {0};
        double _Complex wrapper_vl[4] = {0};
        double _Complex wrapper_vr[4] = {0};
        double _Complex direct_work[64] = {0};
        double _Complex wrapper_work[64] = {0};
        double direct_rwork[8] = {0.0};
        double wrapper_rwork[8] = {0.0};

        fill_desc(desca, 1000);
        fill_desc(descvl, 1100);
        fill_desc(descvr, 1200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        zgeev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr, direct_work,
               &lwork, direct_rwork, &info_direct);
        pzgeev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzgeev info");
        assert_c64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pzgeev a");
        assert_c64_array_eq(wrapper_w, direct_w, 2, 1.0e-12, "pzgeev w");
        assert_c64_array_eq(wrapper_vl, direct_vl, 4, 1.0e-12, "pzgeev vl");
        assert_c64_array_eq(wrapper_vr, direct_vr, 4, 1.0e-12, "pzgeev vr");
    }
}

static void test_pggev_family(void) {
    TEST_CASE("p?ggev matches the underlying generalized eigenvalue drivers");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 3;
        int ja = 5;
        int ib = 7;
        int jb = 9;
        int ilvl = 11;
        int jvl = 13;
        int ilvr = 15;
        int jvr = 17;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        float direct_a[1] = {6.0F};
        float direct_b[1] = {2.0F};
        float wrapper_a[1];
        float wrapper_b[1];
        float direct_alphar[1] = {0.0F};
        float direct_alphai[1] = {0.0F};
        float direct_beta[1] = {0.0F};
        float wrapper_alphar[1] = {0.0F};
        float wrapper_alphai[1] = {0.0F};
        float wrapper_beta[1] = {0.0F};
        float direct_vl[1] = {0.0F};
        float direct_vr[1] = {0.0F};
        float wrapper_vl[1] = {0.0F};
        float wrapper_vr[1] = {0.0F};
        float direct_work[8] = {0.0F};
        float wrapper_work[8] = {0.0F};

        fill_desc(desca, 1300);
        fill_desc(descb, 1400);
        fill_desc(descvl, 1500);
        fill_desc(descvr, 1600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        sggev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alphar, direct_alphai, direct_beta,
               direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, &info_direct);
        psggev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_alphar,
                wrapper_alphai, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr,
                wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "psggev info");
        assert_f32_array_eq(wrapper_a, direct_a, 1, 1.0e-5F, "psggev a");
        assert_f32_array_eq(wrapper_b, direct_b, 1, 1.0e-5F, "psggev b");
        assert_f32_array_eq(wrapper_alphar, direct_alphar, 1, 1.0e-5F, "psggev alphar");
        assert_f32_array_eq(wrapper_alphai, direct_alphai, 1, 1.0e-5F, "psggev alphai");
        assert_f32_array_eq(wrapper_beta, direct_beta, 1, 1.0e-5F, "psggev beta");
        assert_f32_array_eq(wrapper_vl, direct_vl, 1, 1.0e-5F, "psggev vl");
        assert_f32_array_eq(wrapper_vr, direct_vr, 1, 1.0e-5F, "psggev vr");
    }

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 2;
        int ja = 4;
        int ib = 6;
        int jb = 8;
        int ilvl = 10;
        int jvl = 12;
        int ilvr = 14;
        int jvr = 16;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        double direct_a[1] = {6.0};
        double direct_b[1] = {2.0};
        double wrapper_a[1];
        double wrapper_b[1];
        double direct_alphar[1] = {0.0};
        double direct_alphai[1] = {0.0};
        double direct_beta[1] = {0.0};
        double wrapper_alphar[1] = {0.0};
        double wrapper_alphai[1] = {0.0};
        double wrapper_beta[1] = {0.0};
        double direct_vl[1] = {0.0};
        double direct_vr[1] = {0.0};
        double wrapper_vl[1] = {0.0};
        double wrapper_vr[1] = {0.0};
        double direct_work[8] = {0.0};
        double wrapper_work[8] = {0.0};

        fill_desc(desca, 1700);
        fill_desc(descb, 1800);
        fill_desc(descvl, 1900);
        fill_desc(descvr, 2000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        dggev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alphar, direct_alphai, direct_beta,
               direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, &info_direct);
        pdggev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_alphar,
                wrapper_alphai, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr,
                wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdggev info");
        assert_f64_array_eq(wrapper_a, direct_a, 1, 1.0e-12, "pdggev a");
        assert_f64_array_eq(wrapper_b, direct_b, 1, 1.0e-12, "pdggev b");
        assert_f64_array_eq(wrapper_alphar, direct_alphar, 1, 1.0e-12, "pdggev alphar");
        assert_f64_array_eq(wrapper_alphai, direct_alphai, 1, 1.0e-12, "pdggev alphai");
        assert_f64_array_eq(wrapper_beta, direct_beta, 1, 1.0e-12, "pdggev beta");
        assert_f64_array_eq(wrapper_vl, direct_vl, 1, 1.0e-12, "pdggev vl");
        assert_f64_array_eq(wrapper_vr, direct_vr, 1, 1.0e-12, "pdggev vr");
    }
}

static void test_pggevx_family(void) {
    TEST_CASE("p?ggevx matches the underlying expert generalized eigenvalue drivers");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 3;
        int ja = 6;
        int ib = 9;
        int jb = 12;
        int ilvl = 15;
        int jvl = 18;
        int ilvr = 21;
        int jvr = 24;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        float direct_a[1] = {6.0F};
        float direct_b[1] = {2.0F};
        float wrapper_a[1];
        float wrapper_b[1];
        float direct_alphar[1] = {0.0F};
        float direct_alphai[1] = {0.0F};
        float direct_beta[1] = {0.0F};
        float wrapper_alphar[1] = {0.0F};
        float wrapper_alphai[1] = {0.0F};
        float wrapper_beta[1] = {0.0F};
        float direct_vl[1] = {0.0F};
        float direct_vr[1] = {0.0F};
        float wrapper_vl[1] = {0.0F};
        float wrapper_vr[1] = {0.0F};
        float direct_lscale[1] = {0.0F};
        float direct_rscale[1] = {0.0F};
        float wrapper_lscale[1] = {0.0F};
        float wrapper_rscale[1] = {0.0F};
        float direct_rconde[1] = {0.0F};
        float direct_rcondv[1] = {0.0F};
        float wrapper_rconde[1] = {0.0F};
        float wrapper_rcondv[1] = {0.0F};
        float direct_abnrm = 0.0F;
        float direct_bbnrm = 0.0F;
        float wrapper_abnrm = 0.0F;
        float wrapper_bbnrm = 0.0F;
        float direct_work[8] = {0.0F};
        float wrapper_work[8] = {0.0F};

        fill_desc(desca, 2900);
        fill_desc(descb, 3000);
        fill_desc(descvl, 3100);
        fill_desc(descvr, 3200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb, direct_alphar, direct_alphai,
                direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_lscale,
                direct_rscale, &direct_abnrm, &direct_bbnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                direct_iwork, direct_bwork, &info_direct);
        psggevx_(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                 wrapper_alphar, wrapper_alphai, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr,
                 &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale, &wrapper_abnrm,
                 &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_iwork, wrapper_bwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "psggevx info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, "psggevx ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, "psggevx ihi");
        assert_f32_array_eq(wrapper_a, direct_a, 1, 1.0e-5F, "psggevx a");
        assert_f32_array_eq(wrapper_b, direct_b, 1, 1.0e-5F, "psggevx b");
        assert_f32_array_eq(wrapper_alphar, direct_alphar, 1, 1.0e-5F, "psggevx alphar");
        assert_f32_array_eq(wrapper_alphai, direct_alphai, 1, 1.0e-5F, "psggevx alphai");
        assert_f32_array_eq(wrapper_beta, direct_beta, 1, 1.0e-5F, "psggevx beta");
        assert_f32_array_eq(wrapper_lscale, direct_lscale, 1, 1.0e-5F, "psggevx lscale");
        assert_f32_array_eq(wrapper_rscale, direct_rscale, 1, 1.0e-5F, "psggevx rscale");
        assert_f32_array_eq(wrapper_rconde, direct_rconde, 1, 1.0e-5F, "psggevx rconde");
        assert_f32_array_eq(wrapper_rcondv, direct_rcondv, 1, 1.0e-5F, "psggevx rcondv");
        ASSERT_EQ_FLT(wrapper_abnrm, direct_abnrm, 1.0e-5F, "psggevx abnrm");
        ASSERT_EQ_FLT(wrapper_bbnrm, direct_bbnrm, 1.0e-5F, "psggevx bbnrm");
    }

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 4;
        int ja = 8;
        int ib = 12;
        int jb = 16;
        int ilvl = 20;
        int jvl = 24;
        int ilvr = 28;
        int jvr = 32;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        double direct_a[1] = {6.0};
        double direct_b[1] = {2.0};
        double wrapper_a[1];
        double wrapper_b[1];
        double direct_alphar[1] = {0.0};
        double direct_alphai[1] = {0.0};
        double direct_beta[1] = {0.0};
        double wrapper_alphar[1] = {0.0};
        double wrapper_alphai[1] = {0.0};
        double wrapper_beta[1] = {0.0};
        double direct_vl[1] = {0.0};
        double direct_vr[1] = {0.0};
        double wrapper_vl[1] = {0.0};
        double wrapper_vr[1] = {0.0};
        double direct_lscale[1] = {0.0};
        double direct_rscale[1] = {0.0};
        double wrapper_lscale[1] = {0.0};
        double wrapper_rscale[1] = {0.0};
        double direct_rconde[1] = {0.0};
        double direct_rcondv[1] = {0.0};
        double wrapper_rconde[1] = {0.0};
        double wrapper_rcondv[1] = {0.0};
        double direct_abnrm = 0.0;
        double direct_bbnrm = 0.0;
        double wrapper_abnrm = 0.0;
        double wrapper_bbnrm = 0.0;
        double direct_work[8] = {0.0};
        double wrapper_work[8] = {0.0};

        fill_desc(desca, 3300);
        fill_desc(descb, 3400);
        fill_desc(descvl, 3500);
        fill_desc(descvr, 3600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        dggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb, direct_alphar, direct_alphai,
                direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_lscale,
                direct_rscale, &direct_abnrm, &direct_bbnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                direct_iwork, direct_bwork, &info_direct);
        pdggevx_(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                 wrapper_alphar, wrapper_alphai, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr,
                 &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale, &wrapper_abnrm,
                 &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_iwork, wrapper_bwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdggevx info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, "pdggevx ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, "pdggevx ihi");
        assert_f64_array_eq(wrapper_a, direct_a, 1, 1.0e-12, "pdggevx a");
        assert_f64_array_eq(wrapper_b, direct_b, 1, 1.0e-12, "pdggevx b");
        assert_f64_array_eq(wrapper_alphar, direct_alphar, 1, 1.0e-12, "pdggevx alphar");
        assert_f64_array_eq(wrapper_alphai, direct_alphai, 1, 1.0e-12, "pdggevx alphai");
        assert_f64_array_eq(wrapper_beta, direct_beta, 1, 1.0e-12, "pdggevx beta");
        assert_f64_array_eq(wrapper_lscale, direct_lscale, 1, 1.0e-12, "pdggevx lscale");
        assert_f64_array_eq(wrapper_rscale, direct_rscale, 1, 1.0e-12, "pdggevx rscale");
        assert_f64_array_eq(wrapper_rconde, direct_rconde, 1, 1.0e-12, "pdggevx rconde");
        assert_f64_array_eq(wrapper_rcondv, direct_rcondv, 1, 1.0e-12, "pdggevx rcondv");
        ASSERT_TRUE(fabs(wrapper_abnrm - direct_abnrm) <= 1.0e-12, "pdggevx abnrm");
        ASSERT_TRUE(fabs(wrapper_bbnrm - direct_bbnrm) <= 1.0e-12, "pdggevx bbnrm");
    }
}

static void test_pggev_complex_family(void) {
    TEST_CASE("p?ggev complex wrappers match the underlying generalized eigenvalue drivers");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 3;
        int ja = 6;
        int ib = 9;
        int jb = 12;
        int ilvl = 15;
        int jvl = 18;
        int ilvr = 21;
        int jvr = 24;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        lapack_c32_t direct_a[1] = {lc32(6.0F, 0.0F)};
        lapack_c32_t direct_b[1] = {lc32(2.0F, 0.0F)};
        lapack_c32_t wrapper_a[1];
        lapack_c32_t wrapper_b[1];
        lapack_c32_t direct_alpha[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_beta[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_alpha[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_beta[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_vl[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_vr[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_vl[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_vr[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_work[8] = {0};
        lapack_c32_t wrapper_work[8] = {0};
        float direct_rwork[8] = {0.0F};
        float wrapper_rwork[8] = {0.0F};

        fill_desc(desca, 2100);
        fill_desc(descb, 2200);
        fill_desc(descvl, 2300);
        fill_desc(descvr, 2400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        cggev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta, direct_vl, &ldvl,
               direct_vr, &ldvr, direct_work, &lwork, direct_rwork, &info_direct);
        pcggev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_alpha,
                wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr, wrapper_work,
                &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pcggev info");
        assert_lc32_array_eq(wrapper_a, direct_a, 1, 1.0e-5F, "pcggev a");
        assert_lc32_array_eq(wrapper_b, direct_b, 1, 1.0e-5F, "pcggev b");
        assert_lc32_array_eq(wrapper_alpha, direct_alpha, 1, 1.0e-5F, "pcggev alpha");
        assert_lc32_array_eq(wrapper_beta, direct_beta, 1, 1.0e-5F, "pcggev beta");
        assert_lc32_array_eq(wrapper_vl, direct_vl, 1, 1.0e-5F, "pcggev vl");
        assert_lc32_array_eq(wrapper_vr, direct_vr, 1, 1.0e-5F, "pcggev vr");
    }

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 4;
        int ja = 8;
        int ib = 12;
        int jb = 16;
        int ilvl = 20;
        int jvl = 24;
        int ilvr = 28;
        int jvr = 32;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        lapack_c64_t direct_a[1] = {lc64(6.0, 0.0)};
        lapack_c64_t direct_b[1] = {lc64(2.0, 0.0)};
        lapack_c64_t wrapper_a[1];
        lapack_c64_t wrapper_b[1];
        lapack_c64_t direct_alpha[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_beta[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_alpha[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_beta[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_vl[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_vr[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_vl[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_vr[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_work[8] = {0};
        lapack_c64_t wrapper_work[8] = {0};
        double direct_rwork[8] = {0.0};
        double wrapper_rwork[8] = {0.0};

        fill_desc(desca, 2500);
        fill_desc(descb, 2600);
        fill_desc(descvl, 2700);
        fill_desc(descvr, 2800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        zggev_(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta, direct_vl, &ldvl,
               direct_vr, &ldvr, direct_work, &lwork, direct_rwork, &info_direct);
        pzggev_(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_alpha,
                wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr, wrapper_work,
                &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzggev info");
        assert_lc64_array_eq(wrapper_a, direct_a, 1, 1.0e-12, "pzggev a");
        assert_lc64_array_eq(wrapper_b, direct_b, 1, 1.0e-12, "pzggev b");
        assert_lc64_array_eq(wrapper_alpha, direct_alpha, 1, 1.0e-12, "pzggev alpha");
        assert_lc64_array_eq(wrapper_beta, direct_beta, 1, 1.0e-12, "pzggev beta");
        assert_lc64_array_eq(wrapper_vl, direct_vl, 1, 1.0e-12, "pzggev vl");
        assert_lc64_array_eq(wrapper_vr, direct_vr, 1, 1.0e-12, "pzggev vr");
    }
}

static void test_pggevx_complex_family(void) {
    TEST_CASE("p?ggevx complex wrappers match the underlying expert generalized eigenvalue drivers");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int ilvl = 25;
        int jvl = 30;
        int ilvr = 35;
        int jvr = 40;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        lapack_c32_t direct_a[1] = {lc32(6.0F, 0.0F)};
        lapack_c32_t direct_b[1] = {lc32(2.0F, 0.0F)};
        lapack_c32_t wrapper_a[1];
        lapack_c32_t wrapper_b[1];
        lapack_c32_t direct_alpha[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_beta[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_alpha[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_beta[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_vl[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t direct_vr[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_vl[1] = {lc32(0.0F, 0.0F)};
        lapack_c32_t wrapper_vr[1] = {lc32(0.0F, 0.0F)};
        float direct_lscale[1] = {0.0F};
        float direct_rscale[1] = {0.0F};
        float wrapper_lscale[1] = {0.0F};
        float wrapper_rscale[1] = {0.0F};
        float direct_rconde[1] = {0.0F};
        float direct_rcondv[1] = {0.0F};
        float wrapper_rconde[1] = {0.0F};
        float wrapper_rcondv[1] = {0.0F};
        float direct_abnrm = 0.0F;
        float direct_bbnrm = 0.0F;
        float wrapper_abnrm = 0.0F;
        float wrapper_bbnrm = 0.0F;
        lapack_c32_t direct_work[8] = {0};
        lapack_c32_t wrapper_work[8] = {0};
        float direct_rwork[8] = {0.0F};
        float wrapper_rwork[8] = {0.0F};

        fill_desc(desca, 3700);
        fill_desc(descb, 3800);
        fill_desc(descvl, 3900);
        fill_desc(descvr, 4000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        cggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_lscale, direct_rscale,
                &direct_abnrm, &direct_bbnrm, direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork,
                direct_iwork, direct_bwork, &info_direct);
        pcggevx_(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                 wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr,
                 &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale, &wrapper_abnrm, &wrapper_bbnrm,
                 wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_rwork, wrapper_iwork, wrapper_bwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pcggevx info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, "pcggevx ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, "pcggevx ihi");
        assert_lc32_array_eq(wrapper_a, direct_a, 1, 1.0e-5F, "pcggevx a");
        assert_lc32_array_eq(wrapper_b, direct_b, 1, 1.0e-5F, "pcggevx b");
        assert_lc32_array_eq(wrapper_alpha, direct_alpha, 1, 1.0e-5F, "pcggevx alpha");
        assert_lc32_array_eq(wrapper_beta, direct_beta, 1, 1.0e-5F, "pcggevx beta");
        assert_f32_array_eq(wrapper_lscale, direct_lscale, 1, 1.0e-5F, "pcggevx lscale");
        assert_f32_array_eq(wrapper_rscale, direct_rscale, 1, 1.0e-5F, "pcggevx rscale");
        assert_f32_array_eq(wrapper_rconde, direct_rconde, 1, 1.0e-5F, "pcggevx rconde");
        assert_f32_array_eq(wrapper_rcondv, direct_rcondv, 1, 1.0e-5F, "pcggevx rcondv");
        ASSERT_EQ_FLT(wrapper_abnrm, direct_abnrm, 1.0e-5F, "pcggevx abnrm");
        ASSERT_EQ_FLT(wrapper_bbnrm, direct_bbnrm, 1.0e-5F, "pcggevx bbnrm");
    }

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 6;
        int ja = 12;
        int ib = 18;
        int jb = 24;
        int ilvl = 30;
        int jvl = 36;
        int ilvr = 42;
        int jvr = 48;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        lapack_c64_t direct_a[1] = {lc64(6.0, 0.0)};
        lapack_c64_t direct_b[1] = {lc64(2.0, 0.0)};
        lapack_c64_t wrapper_a[1];
        lapack_c64_t wrapper_b[1];
        lapack_c64_t direct_alpha[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_beta[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_alpha[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_beta[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_vl[1] = {lc64(0.0, 0.0)};
        lapack_c64_t direct_vr[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_vl[1] = {lc64(0.0, 0.0)};
        lapack_c64_t wrapper_vr[1] = {lc64(0.0, 0.0)};
        double direct_lscale[1] = {0.0};
        double direct_rscale[1] = {0.0};
        double wrapper_lscale[1] = {0.0};
        double wrapper_rscale[1] = {0.0};
        double direct_rconde[1] = {0.0};
        double direct_rcondv[1] = {0.0};
        double wrapper_rconde[1] = {0.0};
        double wrapper_rcondv[1] = {0.0};
        double direct_abnrm = 0.0;
        double direct_bbnrm = 0.0;
        double wrapper_abnrm = 0.0;
        double wrapper_bbnrm = 0.0;
        lapack_c64_t direct_work[8] = {0};
        lapack_c64_t wrapper_work[8] = {0};
        double direct_rwork[8] = {0.0};
        double wrapper_rwork[8] = {0.0};

        fill_desc(desca, 4100);
        fill_desc(descb, 4200);
        fill_desc(descvl, 4300);
        fill_desc(descvr, 4400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        zggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_lscale, direct_rscale,
                &direct_abnrm, &direct_bbnrm, direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork,
                direct_iwork, direct_bwork, &info_direct);
        pzggevx_(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                 wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr, descvr,
                 &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale, &wrapper_abnrm, &wrapper_bbnrm,
                 wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_rwork, wrapper_iwork, wrapper_bwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzggevx info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, "pzggevx ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, "pzggevx ihi");
        assert_lc64_array_eq(wrapper_a, direct_a, 1, 1.0e-12, "pzggevx a");
        assert_lc64_array_eq(wrapper_b, direct_b, 1, 1.0e-12, "pzggevx b");
        assert_lc64_array_eq(wrapper_alpha, direct_alpha, 1, 1.0e-12, "pzggevx alpha");
        assert_lc64_array_eq(wrapper_beta, direct_beta, 1, 1.0e-12, "pzggevx beta");
        assert_f64_array_eq(wrapper_lscale, direct_lscale, 1, 1.0e-12, "pzggevx lscale");
        assert_f64_array_eq(wrapper_rscale, direct_rscale, 1, 1.0e-12, "pzggevx rscale");
        assert_f64_array_eq(wrapper_rconde, direct_rconde, 1, 1.0e-12, "pzggevx rconde");
        assert_f64_array_eq(wrapper_rcondv, direct_rcondv, 1, 1.0e-12, "pzggevx rcondv");
        ASSERT_TRUE(fabs(wrapper_abnrm - direct_abnrm) <= 1.0e-12, "pzggevx abnrm");
        ASSERT_TRUE(fabs(wrapper_bbnrm - direct_bbnrm) <= 1.0e-12, "pzggevx bbnrm");
    }
}

static void test_phseqr_family(void) {
    TEST_CASE("p?hseqr matches the underlying Hessenberg QR routines");

    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 3;
        int jh = 5;
        int iz = 7;
        int jz = 9;
        int desch[9];
        int descz[9];
        float direct_h[4] = {2.0F, 0.0F, 5.0F, 7.0F};
        float wrapper_h[4];
        float direct_wr[2] = {0.0F, 0.0F};
        float direct_wi[2] = {0.0F, 0.0F};
        float wrapper_wr[2] = {0.0F, 0.0F};
        float wrapper_wi[2] = {0.0F, 0.0F};
        float direct_z[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        float wrapper_z[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        float direct_work[8] = {0.0F};
        float wrapper_work[8] = {0.0F};

        fill_desc(desch, 4500);
        fill_desc(descz, 4600);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        shseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_wr, direct_wi, direct_z, &ldz, direct_work,
                &lwork, &info_direct);
        pshseqr_(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_wr, wrapper_wi, wrapper_z, &iz,
                 &jz, descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pshseqr info");
        assert_f32_array_eq(wrapper_h, direct_h, 4, 1.0e-6F, "pshseqr h");
        assert_f32_array_eq(wrapper_wr, direct_wr, 2, 1.0e-6F, "pshseqr wr");
        assert_f32_array_eq(wrapper_wi, direct_wi, 2, 1.0e-6F, "pshseqr wi");
        assert_f32_array_eq(wrapper_z, direct_z, 4, 1.0e-6F, "pshseqr z");
    }

    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 2;
        int jh = 4;
        int iz = 6;
        int jz = 8;
        int desch[9];
        int descz[9];
        double direct_h[4] = {2.0, 0.0, 5.0, 7.0};
        double wrapper_h[4];
        double direct_wr[2] = {0.0, 0.0};
        double direct_wi[2] = {0.0, 0.0};
        double wrapper_wr[2] = {0.0, 0.0};
        double wrapper_wi[2] = {0.0, 0.0};
        double direct_z[4] = {9.0, 9.0, 9.0, 9.0};
        double wrapper_z[4] = {9.0, 9.0, 9.0, 9.0};
        double direct_work[8] = {0.0};
        double wrapper_work[8] = {0.0};

        fill_desc(desch, 4700);
        fill_desc(descz, 4800);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        dhseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_wr, direct_wi, direct_z, &ldz, direct_work,
                &lwork, &info_direct);
        pdhseqr_(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_wr, wrapper_wi, wrapper_z, &iz,
                 &jz, descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdhseqr info");
        assert_f64_array_eq(wrapper_h, direct_h, 4, 1.0e-12, "pdhseqr h");
        assert_f64_array_eq(wrapper_wr, direct_wr, 2, 1.0e-12, "pdhseqr wr");
        assert_f64_array_eq(wrapper_wi, direct_wi, 2, 1.0e-12, "pdhseqr wi");
        assert_f64_array_eq(wrapper_z, direct_z, 4, 1.0e-12, "pdhseqr z");
    }

    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 5;
        int jh = 10;
        int iz = 15;
        int jz = 20;
        int desch[9];
        int descz[9];
        float _Complex direct_h[4] = {c32(2.0F, 1.0F), c32(0.0F, 0.0F), c32(5.0F, -2.0F), c32(-3.0F, 4.0F)};
        float _Complex wrapper_h[4];
        float _Complex direct_w[2] = {0};
        float _Complex wrapper_w[2] = {0};
        float _Complex direct_z[4] = {c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F)};
        float _Complex wrapper_z[4] = {c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F)};
        float _Complex direct_work[8] = {0};
        float _Complex wrapper_work[8] = {0};

        fill_desc(desch, 4900);
        fill_desc(descz, 5000);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        chseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work, &lwork,
                &info_direct);
        pchseqr_(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz, descz,
                 wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pchseqr info");
        assert_c32_array_eq(wrapper_h, direct_h, 4, 1.0e-5F, "pchseqr h");
        assert_c32_array_eq(wrapper_w, direct_w, 2, 1.0e-5F, "pchseqr w");
        assert_c32_array_eq(wrapper_z, direct_z, 4, 1.0e-5F, "pchseqr z");
    }

    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 6;
        int jh = 12;
        int iz = 18;
        int jz = 24;
        int desch[9];
        int descz[9];
        double _Complex direct_h[4] = {c64(2.0, 1.0), c64(0.0, 0.0), c64(5.0, -2.0), c64(-3.0, 4.0)};
        double _Complex wrapper_h[4];
        double _Complex direct_w[2] = {0};
        double _Complex wrapper_w[2] = {0};
        double _Complex direct_z[4] = {c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0)};
        double _Complex wrapper_z[4] = {c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0)};
        double _Complex direct_work[8] = {0};
        double _Complex wrapper_work[8] = {0};

        fill_desc(desch, 5100);
        fill_desc(descz, 5200);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        zhseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work, &lwork,
                &info_direct);
        pzhseqr_(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz, descz,
                 wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzhseqr info");
        assert_c64_array_eq(wrapper_h, direct_h, 4, 1.0e-12, "pzhseqr h");
        assert_c64_array_eq(wrapper_w, direct_w, 2, 1.0e-12, "pzhseqr w");
        assert_c64_array_eq(wrapper_z, direct_z, 4, 1.0e-12, "pzhseqr z");
    }
}

static void test_psygvd_hegvd_family(void) {
    TEST_CASE("p?sygvd and p?hegvd match the underlying generalized Hermitian drivers");

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int lwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 3;
        int ja = 6;
        int ib = 9;
        int jb = 12;
        int iz = 15;
        int jz = 18;
        int desca[9];
        int descb[9];
        int descz[9];
        float direct_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float direct_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float wrapper_a[9];
        float wrapper_b[9];
        float wrapper_z[9] = {0.0F};
        float direct_w[3] = {0.0F, 0.0F, 0.0F};
        float wrapper_w[3] = {0.0F, 0.0F, 0.0F};
        float direct_work[64] = {0.0F};
        float wrapper_work[64] = {0.0F};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        fill_desc(desca, 5300);
        fill_desc(descb, 5400);
        fill_desc(descz, 5500);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        ssygvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork,
                direct_iwork, &liwork, &info_direct);
        pssygvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
                 wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pssygvd info");
        assert_f32_array_eq(wrapper_a, direct_a, 9, 1.0e-5F, "pssygvd a");
        assert_f32_array_eq(wrapper_b, direct_b, 9, 1.0e-5F, "pssygvd b");
        assert_f32_array_eq(wrapper_w, direct_w, 3, 1.0e-5F, "pssygvd w");
        assert_f32_array_eq(wrapper_z, direct_a, 9, 1.0e-5F, "pssygvd z");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int lwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 2;
        int ja = 4;
        int ib = 6;
        int jb = 8;
        int iz = 10;
        int jz = 12;
        int desca[9];
        int descb[9];
        int descz[9];
        double direct_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double direct_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double wrapper_a[9];
        double wrapper_b[9];
        double wrapper_z[9] = {0.0};
        double direct_w[3] = {0.0, 0.0, 0.0};
        double wrapper_w[3] = {0.0, 0.0, 0.0};
        double direct_work[64] = {0.0};
        double wrapper_work[64] = {0.0};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        fill_desc(desca, 5600);
        fill_desc(descb, 5700);
        fill_desc(descz, 5800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        dsygvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork,
                direct_iwork, &liwork, &info_direct);
        pdsygvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
                 wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdsygvd info");
        assert_f64_array_eq(wrapper_a, direct_a, 9, 1.0e-12, "pdsygvd a");
        assert_f64_array_eq(wrapper_b, direct_b, 9, 1.0e-12, "pdsygvd b");
        assert_f64_array_eq(wrapper_w, direct_w, 3, 1.0e-12, "pdsygvd w");
        assert_f64_array_eq(wrapper_z, direct_a, 9, 1.0e-12, "pdsygvd z");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 4;
        int ja = 8;
        int ib = 12;
        int jb = 16;
        int iz = 20;
        int jz = 24;
        int desca[9];
        int descb[9];
        int descz[9];
        float _Complex direct_a[4] = {c32(2.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(5.0F, 0.0F)};
        float _Complex direct_b[4] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(2.0F, 0.0F)};
        float _Complex wrapper_a[4];
        float _Complex wrapper_b[4];
        float _Complex wrapper_z[4] = {0};
        float direct_w[2] = {0.0F, 0.0F};
        float wrapper_w[2] = {0.0F, 0.0F};
        float _Complex direct_work[64] = {0};
        float _Complex wrapper_work[64] = {0};
        float direct_rwork[64] = {0.0F};
        float wrapper_rwork[64] = {0.0F};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        fill_desc(desca, 5900);
        fill_desc(descb, 6000);
        fill_desc(descz, 6100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        chegvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork,
                direct_rwork, &lrwork, direct_iwork, &liwork, &info_direct);
        pchegvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
                 wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pchegvd info");
        assert_c32_array_eq(wrapper_a, direct_a, 4, 1.0e-5F, "pchegvd a");
        assert_c32_array_eq(wrapper_b, direct_b, 4, 1.0e-5F, "pchegvd b");
        assert_f32_array_eq(wrapper_w, direct_w, 2, 1.0e-5F, "pchegvd w");
        assert_c32_array_eq(wrapper_z, direct_a, 4, 1.0e-5F, "pchegvd z");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int iz = 25;
        int jz = 30;
        int desca[9];
        int descb[9];
        int descz[9];
        double _Complex direct_a[4] = {c64(2.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(5.0, 0.0)};
        double _Complex direct_b[4] = {c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(2.0, 0.0)};
        double _Complex wrapper_a[4];
        double _Complex wrapper_b[4];
        double _Complex wrapper_z[4] = {0};
        double direct_w[2] = {0.0, 0.0};
        double wrapper_w[2] = {0.0, 0.0};
        double _Complex direct_work[64] = {0};
        double _Complex wrapper_work[64] = {0};
        double direct_rwork[64] = {0.0};
        double wrapper_rwork[64] = {0.0};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        fill_desc(desca, 6200);
        fill_desc(descb, 6300);
        fill_desc(descz, 6400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        zhegvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork,
                direct_rwork, &lrwork, direct_iwork, &liwork, &info_direct);
        pzhegvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
                 wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork,
                 &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzhegvd info");
        assert_c64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pzhegvd a");
        assert_c64_array_eq(wrapper_b, direct_b, 4, 1.0e-12, "pzhegvd b");
        assert_f64_array_eq(wrapper_w, direct_w, 2, 1.0e-12, "pzhegvd w");
        assert_c64_array_eq(wrapper_z, direct_a, 4, 1.0e-12, "pzhegvd z");
    }
}

static void test_psygvx_hegvx_family(void) {
    TEST_CASE("p?sygvx and p?hegvx match the underlying expert generalized eigenvalue drivers");

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int ldz = 3;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        int nz = 0;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        float orfac = -1.0F;
        int ia = 3;
        int ja = 6;
        int ib = 9;
        int jb = 12;
        int iz = 15;
        int jz = 18;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[3] = {0};
        int wrapper_ifail[3] = {0};
        int iclustr[6] = {0};
        float gap[6] = {0.0F};
        float direct_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float direct_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float wrapper_a[9];
        float wrapper_b[9];
        float direct_w[3] = {0.0F, 0.0F, 0.0F};
        float wrapper_w[3] = {0.0F, 0.0F, 0.0F};
        float direct_z[9] = {0.0F};
        float wrapper_z[9] = {0.0F};
        float direct_work[64] = {0.0F};
        float wrapper_work[64] = {0.0F};

        fill_desc(desca, 6500);
        fill_desc(descb, 6600);
        fill_desc(descz, 6700);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        ssygvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
                &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork, direct_ifail, &info_direct);
        pssygvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
                 &il, &iu, &abstol, &m_wrapper, &nz, wrapper_w, &orfac, wrapper_z, &iz, &jz, descz, wrapper_work,
                 &lwork, wrapper_iwork, &lwork, wrapper_ifail, iclustr, gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pssygvx info");
        ASSERT_EQ_INT(m_wrapper, m_direct, "pssygvx m");
        assert_f32_array_eq(wrapper_a, direct_a, 9, 1.0e-5F, "pssygvx a");
        assert_f32_array_eq(wrapper_b, direct_b, 9, 1.0e-5F, "pssygvx b");
        assert_f32_array_eq(wrapper_w, direct_w, m_direct, 1.0e-5F, "pssygvx w");
        assert_f32_array_eq(wrapper_z, direct_z, 9, 1.0e-5F, "pssygvx z");
        assert_i32_array_eq(wrapper_ifail, direct_ifail, 3, "pssygvx ifail");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int ldz = 3;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        int nz = 0;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        double orfac = -1.0;
        int ia = 2;
        int ja = 4;
        int ib = 6;
        int jb = 8;
        int iz = 10;
        int jz = 12;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[3] = {0};
        int wrapper_ifail[3] = {0};
        int iclustr[6] = {0};
        double gap[6] = {0.0};
        double direct_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double direct_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double wrapper_a[9];
        double wrapper_b[9];
        double direct_w[3] = {0.0, 0.0, 0.0};
        double wrapper_w[3] = {0.0, 0.0, 0.0};
        double direct_z[9] = {0.0};
        double wrapper_z[9] = {0.0};
        double direct_work[64] = {0.0};
        double wrapper_work[64] = {0.0};

        fill_desc(desca, 6800);
        fill_desc(descb, 6900);
        fill_desc(descz, 7000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        dsygvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
                &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork, direct_ifail, &info_direct);
        pdsygvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
                 &il, &iu, &abstol, &m_wrapper, &nz, wrapper_w, &orfac, wrapper_z, &iz, &jz, descz, wrapper_work,
                 &lwork, wrapper_iwork, &lwork, wrapper_ifail, iclustr, gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pdsygvx info");
        ASSERT_EQ_INT(m_wrapper, m_direct, "pdsygvx m");
        assert_f64_array_eq(wrapper_a, direct_a, 9, 1.0e-12, "pdsygvx a");
        assert_f64_array_eq(wrapper_b, direct_b, 9, 1.0e-12, "pdsygvx b");
        assert_f64_array_eq(wrapper_w, direct_w, m_direct, 1.0e-12, "pdsygvx w");
        assert_f64_array_eq(wrapper_z, direct_z, 9, 1.0e-12, "pdsygvx z");
        assert_i32_array_eq(wrapper_ifail, direct_ifail, 3, "pdsygvx ifail");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldz = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 2;
        float abstol = 0.0F;
        float orfac = -1.0F;
        int ia = 4;
        int ja = 8;
        int ib = 12;
        int jb = 16;
        int iz = 20;
        int jz = 24;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int iclustr[4] = {0};
        float gap[4] = {0.0F};
        float _Complex direct_a[4] = {c32(2.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(5.0F, 0.0F)};
        float _Complex direct_b[4] = {c32(1.0F, 0.0F), c32(0.0F, 0.0F), c32(0.0F, 0.0F), c32(2.0F, 0.0F)};
        float _Complex wrapper_a[4];
        float _Complex wrapper_b[4];
        float direct_w[2] = {0.0F, 0.0F};
        float wrapper_w[2] = {0.0F, 0.0F};
        float _Complex direct_z[4] = {0};
        float _Complex wrapper_z[4] = {0};
        float _Complex direct_work[64] = {0};
        float _Complex wrapper_work[64] = {0};
        float direct_rwork[64] = {0.0F};
        float wrapper_rwork[64] = {0.0F};

        fill_desc(desca, 7100);
        fill_desc(descb, 7200);
        fill_desc(descz, 7300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        chegvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
                &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_rwork, direct_iwork, direct_ifail,
                &info_direct);
        pchegvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
                 &il, &iu, &abstol, &m_wrapper, wrapper_w, wrapper_z, &iz, &jz, descz, &orfac, wrapper_work,
                 &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, wrapper_ifail, iclustr, gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pchegvx info");
        ASSERT_EQ_INT(m_wrapper, m_direct, "pchegvx m");
        assert_c32_array_eq(wrapper_a, direct_a, 4, 1.0e-5F, "pchegvx a");
        assert_c32_array_eq(wrapper_b, direct_b, 4, 1.0e-5F, "pchegvx b");
        assert_f32_array_eq(wrapper_w, direct_w, m_direct, 1.0e-5F, "pchegvx w");
        assert_c32_array_eq(wrapper_z, direct_z, 4, 1.0e-5F, "pchegvx z");
        assert_i32_array_eq(wrapper_ifail, direct_ifail, 2, "pchegvx ifail");
    }

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldz = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 2;
        double abstol = 0.0;
        double orfac = -1.0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int iz = 25;
        int jz = 30;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int iclustr[4] = {0};
        double gap[4] = {0.0};
        double _Complex direct_a[4] = {c64(2.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(5.0, 0.0)};
        double _Complex direct_b[4] = {c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0), c64(2.0, 0.0)};
        double _Complex wrapper_a[4];
        double _Complex wrapper_b[4];
        double direct_w[2] = {0.0, 0.0};
        double wrapper_w[2] = {0.0, 0.0};
        double _Complex direct_z[4] = {0};
        double _Complex wrapper_z[4] = {0};
        double _Complex direct_work[64] = {0};
        double _Complex wrapper_work[64] = {0};
        double direct_rwork[64] = {0.0};
        double wrapper_rwork[64] = {0.0};

        fill_desc(desca, 7400);
        fill_desc(descb, 7500);
        fill_desc(descz, 7600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        zhegvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
                &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_rwork, direct_iwork, direct_ifail,
                &info_direct);
        pzhegvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
                 &il, &iu, &abstol, &m_wrapper, wrapper_w, wrapper_z, &iz, &jz, descz, &orfac, wrapper_work,
                 &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, wrapper_ifail, iclustr, gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, "pzhegvx info");
        ASSERT_EQ_INT(m_wrapper, m_direct, "pzhegvx m");
        assert_c64_array_eq(wrapper_a, direct_a, 4, 1.0e-12, "pzhegvx a");
        assert_c64_array_eq(wrapper_b, direct_b, 4, 1.0e-12, "pzhegvx b");
        assert_f64_array_eq(wrapper_w, direct_w, m_direct, 1.0e-12, "pzhegvx w");
        assert_c64_array_eq(wrapper_z, direct_z, 4, 1.0e-12, "pzhegvx z");
        assert_i32_array_eq(wrapper_ifail, direct_ifail, 2, "pzhegvx ifail");
    }
}

int main(void) {
    srand(42);

    test_pgeev_family();
    test_pggev_complex_family();
    test_pggev_family();
    test_pggevx_complex_family();
    test_pggevx_family();
    test_phseqr_family();
    test_psygvd_hegvd_family();
    test_psygvx_hegvx_family();

    print_test_summary("ScaLAPACK eigen and Hessenberg wrapper strengthening");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
