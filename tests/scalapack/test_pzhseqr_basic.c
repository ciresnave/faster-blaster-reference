#include "../test_common.h"

extern void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                    double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info);
extern void pzhseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ih,
                     int *jh, int *desch, double _Complex *w, double _Complex *z, int *iz, int *jz, int *descz,
                     double _Complex *work, int *lwork, int *info);

static void assert_pzhseqr_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHSEQR_FN pzhseqr_
#define SCALAPACK_PHSEQR_DIRECT_FN zhseqr_
#define SCALAPACK_PHSEQR_LABEL "pzhseqr"
#define SCALAPACK_PHSEQR_TYPE double _Complex
#define SCALAPACK_PHSEQR_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHSEQR_ASSERT_EQ(actual, expected, label) assert_pzhseqr_eq((actual), (expected), (label))

#include "scalapack_phseqr_test_template.h"
