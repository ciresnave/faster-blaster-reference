#include "../test_common.h"

extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                   int *info);
extern void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                    int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work,
                    int *lwork, float *rwork, int *info);

static void assert_pcsygv_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, 1.0e-5F, label);
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, 1.0e-5F, label);
}

static void assert_pcsygv_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PSYGV_COMPLEX_FN pcsygv_
#define SCALAPACK_PSYGV_COMPLEX_DIRECT_FN csygv_
#define SCALAPACK_PSYGV_COMPLEX_LABEL "pcsygv"
#define SCALAPACK_PSYGV_COMPLEX_TYPE float _Complex
#define SCALAPACK_PSYGV_COMPLEX_REAL_TYPE float
#define SCALAPACK_PSYGV_COMPLEX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYGV_COMPLEX_ASSERT_EQ(actual, expected, label) assert_pcsygv_complex_eq((actual), (expected), (label))
#define SCALAPACK_PSYGV_COMPLEX_ASSERT_REAL_EQ(actual, expected, label) assert_pcsygv_real_eq((actual), (expected), (label))

#include "scalapack_psygv_complex_test_template.h"