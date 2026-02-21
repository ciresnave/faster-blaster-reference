#include "blas_complex.h"
/**  * clangt - Return norm of tridiagonal matrix (complex single)  */                \
#include<math.h> float clangt_(char *norm, int *n, float_complex *dl,                 \
LAPACK_AUX
                               float_complex *d, float_complex *du){                  \
    int nn = *n; float value = 0.0f; char norm_type = *norm;                          \
    if (nn <= 0) return value; if (norm_type == 'M' || norm_type == 'm'){             \
        /* Max absolute value */ for (int i = 0; i < nn - 1; i++){                    \
            float temp = cabsf(dl[i]);                                                \
            if (temp > value) value = temp;} for (int i = 0; i < nn; i++){            \
            float temp = cabsf(d[i]);                                                 \
            if (temp > value) value = temp;} for (int i = 0; i < nn - 1; i++){        \
            float temp = cabsf(du[i]);                                                \
            if (temp > value) value =                                                 \
                temp;}} else if (norm_type == '1' || norm_type == 'O' ||              \
                                 norm_type ==                                         \
                                     'o'){/* One norm */ if (nn == 1){                \
        value = cabsf(d[0]);} else {                                                  \
        value = cabsf(d[0]) + cabsf(du[0]);                                           \
        float temp = cabsf(d[nn - 1]) + cabsf(dl[nn - 2]);                            \
        if (temp > value) value = temp; for (int i = 1; i < nn - 1; i++){             \
            temp = cabsf(d[i]) + cabsf(dl[i - 1]) + cabsf(du[i]);                     \
            if (temp > value) value =                                                 \
                temp;}}} else if (norm_type == 'I' ||                                 \
                                  norm_type ==                                        \
                                      'i'){/* Infinity norm (same as one norm         \
                                              for symmetric tridiagonal) */           \
                                           if (nn ==                                  \
                                               1){value = cabsf(d[0]);} else {        \
                                               value =                                \
                                                   cabsf(d[0]) + cabsf(du[0]);        \
                                               float temp = cabsf(d[nn - 1]) +        \
                                                            cabsf(dl[nn - 2]);        \
                                               if (temp > value) value = temp;        \
                                               for (int i = 1; i < nn - 1;            \
                                                    i++){                             \
                                                   temp = cabsf(d[i]) +               \
                                                          cabsf(dl[i - 1]) +          \
                                                          cabsf(du[i]);               \
                                                   if (temp > value) value =          \
                                                       temp;}}} else if (norm_type == \
                                                                             'F' ||   \
                                                                         norm_type == \
                                                                             'f' ||   \
                                                                         norm_type == \
                                                                             'E' ||   \
                                                                         norm_type == \
                                                                             'e'){    \
        /* Frobenius norm */ float scale = 0.0f, sum = 1.0f;                          \
        for (int i = 0; i < nn - 1;                                                   \
             i++){float absval = cabsf(dl[i]); if (absval >                           \
                                                   0.0f){if (scale < absval){         \
            sum = 1.0f + sum * (scale / absval) * (scale / absval);                   \
            scale = absval;} else {                                                   \
            sum += (absval / scale) * (absval / scale);}}} for (int i = 0;            \
                                                                i < nn; i++){         \
            float absval = cabsf(d[i]);                                               \
            if (absval > 0.0f){if (scale < absval){                                   \
                sum = 1.0f + sum * (scale / absval) * (scale / absval);               \
                scale = absval;} else {                                               \
                sum += (absval / scale) *                                             \
                       (absval / scale);}}} for (int i = 0; i < nn - 1; i++){         \
            float absval = cabsf(du[i]);                                              \
            if (absval > 0.0f){if (scale < absval){                                   \
                sum = 1.0f + sum * (scale / absval) * (scale / absval);               \
                scale = absval;} else {sum += (absval / scale) *                      \
                                              (absval / scale);}}} value =            \
            scale * sqrtf(sum);} return value;}



