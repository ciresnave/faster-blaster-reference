#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_c64_t;

extern void zggev_(char *jobvl, char *jobvr, int *n, lapack_c64_t *a, int *lda, lapack_c64_t *b, int *ldb,
                   lapack_c64_t *alpha, lapack_c64_t *beta, lapack_c64_t *vl, int *ldvl, lapack_c64_t *vr,
                   int *ldvr, lapack_c64_t *work, int *lwork, double *rwork, int *info);
extern void pzggev_(const char *jobvl, const char *jobvr, int *n, lapack_c64_t *a, int *ia, int *ja, int *desca,
                    lapack_c64_t *b, int *ib, int *jb, int *descb, lapack_c64_t *alpha, lapack_c64_t *beta,
                    lapack_c64_t *vl, int *ilvl, int *jvl, int *descvl, lapack_c64_t *vr, int *ilvr, int *jvr,
                    int *descvr, lapack_c64_t *work, int *lwork, double *rwork, int *info);

static void assert_pzggev_eq(lapack_c64_t actual, lapack_c64_t expected, const char *label) {
    ASSERT_EQ_DBL(actual.r, expected.r, 1.0e-12, label);
    ASSERT_EQ_DBL(actual.i, expected.i, 1.0e-12, label);
}

#define SCALAPACK_PGGEV_FN pzggev_
#define SCALAPACK_PGGEV_DIRECT_FN zggev_
#define SCALAPACK_PGGEV_LABEL "pzggev"
#define SCALAPACK_PGGEV_TYPE lapack_c64_t
#define SCALAPACK_PGGEV_REAL_TYPE double
#define SCALAPACK_PGGEV_VALUE(real_part, imag_part) ((lapack_c64_t){(real_part), (imag_part)})
#define SCALAPACK_PGGEV_ASSERT_EQ(actual, expected, label) assert_pzggev_eq((actual), (expected), (label))

#include "scalapack_pggev_test_template.h"
