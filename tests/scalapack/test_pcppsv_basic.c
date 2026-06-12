#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPSV_LABEL "pcppsv"
#define SCALAPACK_PPSV_TYPE float _Complex
#define SCALAPACK_PPSV_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_PPSV_ASSERT_EQ(actual, expected, label)                                                      \
    do {                                                                                                       \
        char real_label[128];                                                                                  \
        char imag_label[128];                                                                                  \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                        \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                        \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, real_label);                                 \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, imag_label);                                 \
    } while (0)
#define SCALAPACK_PPSV_CALL(...) pcppsv_(__VA_ARGS__)
#define SCALAPACK_PPSV_SOLVE_AP SCALAPACK_PPSV_VALUE(4.0, 0.0), SCALAPACK_PPSV_VALUE(1.0, -1.0), SCALAPACK_PPSV_VALUE(3.0, 0.0)
#define SCALAPACK_PPSV_SOLVE_B SCALAPACK_PPSV_VALUE(5.0, 1.0), SCALAPACK_PPSV_VALUE(6.0, -1.0)
#define SCALAPACK_PPSV_SOLVE_EXPECTED_B SCALAPACK_PPSV_VALUE(1.0, 1.0), SCALAPACK_PPSV_VALUE(2.0, -1.0)
#define SCALAPACK_PPSV_MULTI_B SCALAPACK_PPSV_VALUE(5.0, 1.0), SCALAPACK_PPSV_VALUE(6.0, -1.0), SCALAPACK_PPSV_VALUE(1.0, -1.0), SCALAPACK_PPSV_VALUE(3.0, 0.0)
#define SCALAPACK_PPSV_MULTI_EXPECTED_B SCALAPACK_PPSV_VALUE(1.0, 1.0), SCALAPACK_PPSV_VALUE(2.0, -1.0), SCALAPACK_PPSV_VALUE(0.0, 0.0), SCALAPACK_PPSV_VALUE(1.0, 0.0)

#include "scalapack_pppsv_test_template.h"
