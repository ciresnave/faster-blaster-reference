#include "../test_common.h"

extern void dsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b,
                   int *ldb, double *w, double *work, int *lwork, int *info);
extern void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja,
                    int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork,
                    int *info);

#define SCALAPACK_PSYGV_REAL_FN pdsygv_
#define SCALAPACK_PSYGV_REAL_DIRECT_FN dsygv_
#define SCALAPACK_PSYGV_REAL_LABEL "pdsygv"
#define SCALAPACK_PSYGV_REAL_TYPE double
#define SCALAPACK_PSYGV_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psygv_real_test_template.h"