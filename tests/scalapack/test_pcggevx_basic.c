#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_c32_t;

extern void cggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, lapack_c32_t *a, int *lda,
                    lapack_c32_t *b, int *ldb, lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl,
                    int *ldvl, lapack_c32_t *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale,
                    float *abnrm, float *bbnrm, float *rconde, float *rcondv, lapack_c32_t *work, int *lwork,
                    float *rwork, int *iwork, int *bwork, int *info);
extern void pcggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     lapack_c32_t *a, int *ia, int *ja, int *desca, lapack_c32_t *b, int *ib, int *jb, int *descb,
                     lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl, int *ilvl, int *jvl, int *descvl,
                     lapack_c32_t *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, float *lscale,
                     float *rscale, float *abnrm, float *bbnrm, float *rconde, float *rcondv, lapack_c32_t *work,
                     int *lwork, float *rwork, int *iwork, int *bwork, int *info);

static void assert_pcggevx_eq(lapack_c32_t actual, lapack_c32_t expected, const char *label) {
    ASSERT_EQ_FLT(actual.r, expected.r, 1.0e-5F, label);
    ASSERT_EQ_FLT(actual.i, expected.i, 1.0e-5F, label);
}

static void assert_pcggevx_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PGGEVX_FN pcggevx_
#define SCALAPACK_PGGEVX_DIRECT_FN cggevx_
#define SCALAPACK_PGGEVX_LABEL "pcggevx"
#define SCALAPACK_PGGEVX_TYPE lapack_c32_t
#define SCALAPACK_PGGEVX_VALUE(real_part, imag_part) ((lapack_c32_t){(real_part), (imag_part)})
#define SCALAPACK_PGGEVX_REAL_TYPE float
#define SCALAPACK_PGGEVX_ASSERT_EQ(actual, expected, label) assert_pcggevx_eq((actual), (expected), (label))
#define SCALAPACK_PGGEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pcggevx_real_eq((actual), (expected), (label))

#include "scalapack_pggevx_test_template.h"
