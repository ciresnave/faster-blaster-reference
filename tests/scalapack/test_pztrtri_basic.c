#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRTRI_LABEL "pztrtri"
#define SCALAPACK_TRTRI_TYPE double _Complex
#define SCALAPACK_TRTRI_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_TRTRI_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, real_label);                                        \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, imag_label);                                        \
    } while (0)
#define SCALAPACK_TRTRI_CALL(...) pztrtri_(__VA_ARGS__)
#define SCALAPACK_TRTRI_INVERSE_INPUT \
    SCALAPACK_TRTRI_VALUE(2.0, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(1.0, 1.0), SCALAPACK_TRTRI_VALUE(4.0, 0.0)
#define SCALAPACK_TRTRI_INVERSE_EXPECTED \
    SCALAPACK_TRTRI_VALUE(0.5, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(-0.125, -0.125), SCALAPACK_TRTRI_VALUE(0.25, 0.0)

#include "scalapack_trtri_test_template.h"
