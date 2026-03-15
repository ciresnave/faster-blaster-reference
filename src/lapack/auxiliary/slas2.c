#include <blas_reference.h>
/* SLAS2: Compute the singular values of the 2-by-2 matrix
 *   [ A  B ]
 *   [ 0  C ]
 * Output: RT1 = SSMIN (smaller), RT2 = SSMAX (larger singular value). */
LAPACK_AUX FBR_EXPORT void slas2_(float *a, float *b, float *c, float *rt1, float *rt2) {
    float fa = fabsf(*a);
    float ga = fabsf(*b);
    float ha = fabsf(*c);
    float fhmin = fminf(fa, ha);
    float fhmax = fmaxf(fa, ha);

    if (fhmin == 0.0f) {
        *rt1 = 0.0f;   /* ssmin = 0 */
        if (fhmax == 0.0f) {
            *rt2 = ga;
        } else {
            float lo = fminf(fhmax, ga);
            float hi = fmaxf(fhmax, ga);
            float r  = lo / hi;
            *rt2 = hi * sqrtf(1.0f + r * r);
        }
    } else {
        if (ga < fhmax) {
            float as_ = 1.0f + fhmin / fhmax;
            float at  = (fhmax - fhmin) / fhmax;
            float au  = (ga / fhmax) * (ga / fhmax);
            float cv  = 2.0f / (sqrtf(as_ * as_ + au) + sqrtf(at * at + au));
            *rt1 = fhmin * cv;
            *rt2 = fhmax / cv;
        } else {
            float au = fhmax / ga;
            if (au == 0.0f) {
                *rt1 = (fhmin * fhmax) / ga;
                *rt2 = ga;
            } else {
                float as_ = 1.0f + fhmin / fhmax;
                float at  = (fhmax - fhmin) / fhmax;
                float cv  = 1.0f / (sqrtf(1.0f + (as_ * au) * (as_ * au)) +
                                    sqrtf(1.0f + (at  * au) * (at  * au)));
                *rt1 = (fhmin * cv) * au * 2.0f;
                *rt2 = ga / (cv * 2.0f);
            }
        }
    }
}

/* slas2: no-underscore C alias for Fortran-convention slas2_ */
FBR_EXPORT void slas2(float *a, float *b, float *c, float *rt1, float *rt2) {
    slas2_(a, b, c, rt1, rt2);
}
