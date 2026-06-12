#include "../test_common.h"

extern void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s,
                    double *rcond, int *rank, double *work, int *lwork, int *info);
extern void pdgelss_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib,
                     int *jb, int *descb, double *s, double *rcond, int *rank, double *work, int *lwork,
                     int *info);

#define SCALAPACK_PGELSS_REAL_FN pdgelss_
#define SCALAPACK_PGELSS_REAL_DIRECT_FN dgelss_
#define SCALAPACK_PGELSS_REAL_LABEL "pdgelss"
#define SCALAPACK_PGELSS_REAL_TYPE double
#define SCALAPACK_PGELSS_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PGELSS_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgelss_real_test_template.h"