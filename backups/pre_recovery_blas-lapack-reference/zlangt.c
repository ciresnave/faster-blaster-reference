#include "blas_complex.h"
/**  * zlangt - Return norm of tridiagonal matrix (complex double)  */                \
#include<math.h> double zlangt_(char *norm, int *n, double_complex *dl,               \
LAPACK_AUX
                                double_complex *d, double_complex *du){               \
    int nn = *n; double value = 0.0; char norm_type = *norm;                          \
    if (nn <= 0) return value; if (norm_type == 'M' || norm_type == 'm'){             \
        /* Max absolute value */ for (int i = 0; i < nn - 1; i++){                    \
            double temp = cabs(dl[i]);                                                \
            if (temp > value) value = temp;} for (int i = 0; i < nn; i++){            \
            double temp = cabs(d[i]);                                                 \
            if (temp > value) value = temp;} for (int i = 0; i < nn - 1; i++){        \
            double temp = cabs(du[i]);                                                \
            if (temp > value) value =                                                 \
                temp;}} else if (norm_type == '1' || norm_type == 'O' ||              \
                                 norm_type ==                                         \
                                     'o'){/* One norm */ if (nn == 1){                \
        value = cabs(d[0]);} else {                                                   \
        value = cabs(d[0]) + cabs(du[0]);                                             \
        double temp = cabs(d[nn - 1]) + cabs(dl[nn - 2]);                             \
        if (temp > value) value = temp; for (int i = 1; i < nn - 1; i++){             \
            temp = cabs(d[i]) + cabs(dl[i - 1]) + cabs(du[i]);                        \
            if (temp > value) value =                                                 \
                temp;}}} else if (norm_type == 'I' ||                                 \
                                  norm_type ==                                        \
                                      'i'){/* Infinity norm (same as one norm         \
                                              for symmetric tridiagonal) */           \
                                           if (nn ==                                  \
                                               1){value = cabs(d[0]);} else {         \
                                               value =                                \
                                                   cabs(d[0]) + cabs(du[0]);          \
                                               double temp = cabs(d[nn - 1]) +        \
                                                             cabs(dl[nn - 2]);        \
                                               if (temp > value) value = temp;        \
                                               for (int i = 1; i < nn - 1;            \
                                                    i++){                             \
                                                   temp = cabs(d[i]) +                \
                                                          cabs(dl[i - 1]) +           \
                                                          cabs(du[i]);                \
                                                   if (temp > value) value =          \
                                                       temp;}}} else if (norm_type == \
                                                                             'F' ||   \
                                                                         norm_type == \
                                                                             'f' ||   \
                                                                         norm_type == \
                                                                             'E' ||   \
                                                                         norm_type == \
                                                                             'e'){    \
        /* Frobenius norm */ double scale = 0.0, sum = 1.0;                           \
        for (int i = 0; i < nn - 1;                                                   \
             i++){double absval = cabs(dl[i]); if (absval >                           \
                                                   0.0){if (scale < absval){          \
            sum = 1.0 + sum * (scale / absval) * (scale / absval);                    \
            scale = absval;} else {                                                   \
            sum += (absval / scale) * (absval / scale);}}} for (int i = 0;            \
                                                                i < nn; i++){         \
            double absval = cabs(d[i]); if (absval > 0.0){if (scale < absval){        \
                sum = 1.0 + sum * (scale / absval) * (scale / absval);                \
                scale = absval;} else {                                               \
                sum += (absval / scale) *                                             \
                       (absval / scale);}}} for (int i = 0; i < nn - 1; i++){         \
            double absval = cabs(du[i]);                                              \
            if (absval > 0.0){if (scale < absval){                                    \
                sum = 1.0 + sum * (scale / absval) * (scale / absval);                \
                scale = absval;} else {sum += (absval / scale) *                      \
                                              (absval / scale);}}} value =            \
            scale * sqrt(sum);} return value;}



