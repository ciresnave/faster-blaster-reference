#include "../test_common.h"

extern void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
                    int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float *work,
                    int *lwork, int *iwork, int *info);
extern void psgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     float *a, int *ia, int *ja, int *desca, float *wr, float *wi, float *vl, int *ldvl,
                     float *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
                     float *rcondv, float *work, int *lwork, int *iwork, int *info);

#define SCALAPACK_PGEEVX_REAL_FN psgeevx_
#define SCALAPACK_PGEEVX_REAL_DIRECT_FN sgeevx_
#define SCALAPACK_PGEEVX_REAL_LABEL "psgeevx"
#define SCALAPACK_PGEEVX_REAL_TYPE float
#define SCALAPACK_PGEEVX_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PGEEVX_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pgeevx_real_test_template.h"