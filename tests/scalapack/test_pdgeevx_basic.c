#include "../test_common.h"

extern void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    double *a, int *lda, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
                    int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv,
                    double *work, int *lwork, int *iwork, int *info);
extern void pdgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     double *a, int *ia, int *ja, int *desca, double *wr, double *wi, double *vl, int *ldvl,
                     double *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
                     double *rcondv, double *work, int *lwork, int *iwork, int *info);

#define SCALAPACK_PGEEVX_REAL_FN pdgeevx_
#define SCALAPACK_PGEEVX_REAL_DIRECT_FN dgeevx_
#define SCALAPACK_PGEEVX_REAL_LABEL "pdgeevx"
#define SCALAPACK_PGEEVX_REAL_TYPE double
#define SCALAPACK_PGEEVX_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PGEEVX_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgeevx_real_test_template.h"