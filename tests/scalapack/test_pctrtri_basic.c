#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRTRI_LABEL "pctrtri"
#define SCALAPACK_TRTRI_TYPE float _Complex
#define SCALAPACK_TRTRI_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_TRTRI_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, real_label);                                      \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, imag_label);                                      \
    } while (0)
#define SCALAPACK_TRTRI_CALL(...) pctrtri_(__VA_ARGS__)
#define SCALAPACK_TRTRI_INVERSE_INPUT \
    SCALAPACK_TRTRI_VALUE(2.0, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(1.0, 1.0), SCALAPACK_TRTRI_VALUE(4.0, 0.0)
#define SCALAPACK_TRTRI_INVERSE_EXPECTED \
    SCALAPACK_TRTRI_VALUE(0.5, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(-0.125, -0.125), SCALAPACK_TRTRI_VALUE(0.25, 0.0)

#include "scalapack_trtri_test_template.h"
