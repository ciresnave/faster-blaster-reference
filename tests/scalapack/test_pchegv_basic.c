#include "../test_common.h"

extern void chegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                   int *info);
extern void pchegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                    int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work,
                    int *lwork, float *rwork, int *info);

static void assert_pchegv_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pchegv_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEGV_FN pchegv_
#define SCALAPACK_PHEGV_DIRECT_FN chegv_
#define SCALAPACK_PHEGV_LABEL "pchegv"
#define SCALAPACK_PHEGV_TYPE float _Complex
#define SCALAPACK_PHEGV_REAL_TYPE float
#define SCALAPACK_PHEGV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEGV_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pchegv_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGV_ASSERT_REAL_EQ(actual, expected, label) assert_pchegv_real_eq((actual), (expected), (label))

#include "scalapack_phegv_test_template.h"

/* End of test_pchegv_basic.c */