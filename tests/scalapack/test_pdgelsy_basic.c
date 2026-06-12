#include "../test_common.h"

extern void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt,
                    double *rcond, int *rank, double *work, int *lwork, int *info);
extern void pdgelsy_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib,
                     int *jb, int *descb, int *jpvt, double *rcond, int *rank, double *work, int *lwork,
                     int *info);

#define SCALAPACK_PGELSY_REAL_FN pdgelsy_
#define SCALAPACK_PGELSY_REAL_DIRECT_FN dgelsy_
#define SCALAPACK_PGELSY_REAL_LABEL "pdgelsy"
#define SCALAPACK_PGELSY_REAL_TYPE double
#define SCALAPACK_PGELSY_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PGELSY_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgelsy_real_test_template.h"