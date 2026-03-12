#include <blas_reference.h>
/* DLAS2: Compute the singular values of the 2-by-2 matrix
 *   [ A  B ]
 *   [ 0  C ]
 * Output: RT1 = SSMIN (smaller), RT2 = SSMAX (larger singular value). */
LAPACK_AUX FBR_EXPORT void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2) {
    double fa = fabs(*a);
    double ga = fabs(*b);
    double ha = fabs(*c);
    double fhmin = fmin(fa, ha);
    double fhmax = fmax(fa, ha);

    if (fhmin == 0.0) {
        *rt1 = 0.0;   /* ssmin = 0 */
        if (fhmax == 0.0) {
            *rt2 = ga;
        } else {
            double lo = fmin(fhmax, ga);
            double hi = fmax(fhmax, ga);
            double r  = lo / hi;
            *rt2 = hi * sqrt(1.0 + r * r);
        }
    } else {
        if (ga < fhmax) {
            double as_ = 1.0 + fhmin / fhmax;
            double at  = (fhmax - fhmin) / fhmax;
            double au  = (ga / fhmax) * (ga / fhmax);
            double cv  = 2.0 / (sqrt(as_ * as_ + au) + sqrt(at * at + au));
            *rt1 = fhmin * cv;
            *rt2 = fhmax / cv;
        } else {
            double au = fhmax / ga;
            if (au == 0.0) {
                *rt1 = (fhmin * fhmax) / ga;
                *rt2 = ga;
            } else {
                double as_ = 1.0 + fhmin / fhmax;
                double at  = (fhmax - fhmin) / fhmax;
                double cv  = 1.0 / (sqrt(1.0 + (as_ * au) * (as_ * au)) +
                                    sqrt(1.0 + (at  * au) * (at  * au)));
                *rt1 = (fhmin * cv) * au * 2.0;
                *rt2 = ga / (cv * 2.0);
            }
        }
    }
}

/* dlas2: no-underscore C alias for Fortran-convention dlas2_ */
FBR_EXPORT void dlas2(double *a, double *b, double *c, double *rt1, double *rt2) {
    dlas2_(a, b, c, rt1, rt2);
}
