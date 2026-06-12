#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_c32_t;

extern void cggev_(char *jobvl, char *jobvr, int *n, lapack_c32_t *a, int *lda, lapack_c32_t *b, int *ldb,
                   lapack_c32_t *alpha, lapack_c32_t *beta, lapack_c32_t *vl, int *ldvl, lapack_c32_t *vr,
                   int *ldvr, lapack_c32_t *work, int *lwork, float *rwork, int *info);
extern void pcggev_(const char *jobvl, const char *jobvr, int *n, lapack_c32_t *a, int *ia, int *ja, int *desca,
                    lapack_c32_t *b, int *ib, int *jb, int *descb, lapack_c32_t *alpha, lapack_c32_t *beta,
                    lapack_c32_t *vl, int *ilvl, int *jvl, int *descvl, lapack_c32_t *vr, int *ilvr, int *jvr,
                    int *descvr, lapack_c32_t *work, int *lwork, float *rwork, int *info);

static void assert_pcggev_eq(lapack_c32_t actual, lapack_c32_t expected, const char *label) {
    ASSERT_EQ_FLT(actual.r, expected.r, 1.0e-5F, label);
    ASSERT_EQ_FLT(actual.i, expected.i, 1.0e-5F, label);
}

#define SCALAPACK_PGGEV_FN pcggev_
#define SCALAPACK_PGGEV_DIRECT_FN cggev_
#define SCALAPACK_PGGEV_LABEL "pcggev"
#define SCALAPACK_PGGEV_TYPE lapack_c32_t
#define SCALAPACK_PGGEV_REAL_TYPE float
#define SCALAPACK_PGGEV_VALUE(real_part, imag_part) ((lapack_c32_t){(real_part), (imag_part)})
#define SCALAPACK_PGGEV_ASSERT_EQ(actual, expected, label) assert_pcggev_eq((actual), (expected), (label))

#include "scalapack_pggev_test_template.h"
