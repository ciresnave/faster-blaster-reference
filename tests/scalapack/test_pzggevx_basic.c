#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_c64_t;

extern void zggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, lapack_c64_t *a, int *lda,
                    lapack_c64_t *b, int *ldb, lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl,
                    int *ldvl, lapack_c64_t *vr, int *ldvr, int *ilo, int *ihi, double *lscale, double *rscale,
                    double *abnrm, double *bbnrm, double *rconde, double *rcondv, lapack_c64_t *work, int *lwork,
                    double *rwork, int *iwork, int *bwork, int *info);
extern void pzggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     lapack_c64_t *a, int *ia, int *ja, int *desca, lapack_c64_t *b, int *ib, int *jb, int *descb,
                     lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl, int *ilvl, int *jvl, int *descvl,
                     lapack_c64_t *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, double *lscale,
                     double *rscale, double *abnrm, double *bbnrm, double *rconde, double *rcondv,
                     lapack_c64_t *work, int *lwork, double *rwork, int *iwork, int *bwork, int *info);

static void assert_pzggevx_eq(lapack_c64_t actual, lapack_c64_t expected, const char *label) {
    ASSERT_EQ_DBL(actual.r, expected.r, 1.0e-12, label);
    ASSERT_EQ_DBL(actual.i, expected.i, 1.0e-12, label);
}

static void assert_pzggevx_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PGGEVX_FN pzggevx_
#define SCALAPACK_PGGEVX_DIRECT_FN zggevx_
#define SCALAPACK_PGGEVX_LABEL "pzggevx"
#define SCALAPACK_PGGEVX_TYPE lapack_c64_t
#define SCALAPACK_PGGEVX_VALUE(real_part, imag_part) ((lapack_c64_t){(real_part), (imag_part)})
#define SCALAPACK_PGGEVX_REAL_TYPE double
#define SCALAPACK_PGGEVX_ASSERT_EQ(actual, expected, label) assert_pzggevx_eq((actual), (expected), (label))
#define SCALAPACK_PGGEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pzggevx_real_eq((actual), (expected), (label))

#include "scalapack_pggevx_test_template.h"
