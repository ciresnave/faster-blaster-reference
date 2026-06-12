/**
 * @file clags2.c
 * @brief CLAGS2 - Compute 2-by-2 unitary matrices U, V, Q (complex single)
 *
 * Computes 2-by-2 unitary matrices U, V, Q such that the rows of
 * transformed A = U^H * A * Q and B = V^H * B * Q are parallel.
 *
 * Note: A1, A3, B1, B3 are real. A2, B2 are complex.
 *       CSU, CSV, CSQ are real. SNU, SNV, SNQ are complex.
 */
#include <blas_reference.h>
#include <math.h>

extern void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax, float *snr, float *csr, float *snl,
                    float *csl);
extern void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);

/* ABS1(z) = |Re(z)| + |Im(z)| — matches Fortran ABS1 statement function */
static float abs1(float _Complex z) {
    return fabsf(__real__ z) + fabsf(__imag__ z);
}

LAPACK_AUX FBR_EXPORT void clags2_(int *upper, float *a1, float _Complex *a2, float *a3, float *b1, float _Complex *b2,
                                   float *b3, float *csu, float _Complex *snu, float *csv, float _Complex *snv,
                                   float *csq, float _Complex *snq) {
    float a, d, fb, fc;
    float s1, s2, snr, csr, snl, csl;
    float ua11r, ua22r, vb11r, vb22r;
    float aua12, avb12, aua22, avb22, aua21, avb21, aua11, avb11;
    float _Complex b_val, c_val, d1;
    float _Complex ua12, ua21, ua22, ua11;
    float _Complex vb12, vb21, vb22, vb11;
    float _Complex r;

    if (*upper) {
        /* Upper triangular: C = A * adj(B) = ( a b ; 0 d ) */
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        b_val = (*a2) * (*b1) - (*a1) * (*b2);
        fb = cabsf(b_val);

        /* Transform complex C to real by unitary diagonal diag(1,D1) */
        d1 = 1.0f;
        if (fb != 0.0f)
            d1 = b_val / fb;

        /* SVD of real 2x2 triangular C */
        slasv2_(&a, &fb, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabsf(csl) >= fabsf(snl) || fabsf(csr) >= fabsf(snr)) {
            ua11r = csl * (*a1);
            ua12 = csl * (*a2) + d1 * snl * (*a3);

            vb11r = csr * (*b1);
            vb12 = csr * (*b2) + d1 * snr * (*b3);

            aua12 = fabsf(csl) * abs1(*a2) + fabsf(snl) * fabsf(*a3);
            avb12 = fabsf(csr) * abs1(*b2) + fabsf(snr) * fabsf(*b3);

            if ((fabsf(ua11r) + abs1(ua12)) == 0.0f) {
                float _Complex neg_vb11r = -vb11r;
                float _Complex conj_vb12;
                __real__ conj_vb12 = __real__ vb12;
                __imag__ conj_vb12 = -__imag__ vb12;
                clartg_(&neg_vb11r, &conj_vb12, csq, snq, &r);
            } else if ((fabsf(vb11r) + abs1(vb12)) == 0.0f) {
                float _Complex neg_ua11r = -ua11r;
                float _Complex conj_ua12;
                __real__ conj_ua12 = __real__ ua12;
                __imag__ conj_ua12 = -__imag__ ua12;
                clartg_(&neg_ua11r, &conj_ua12, csq, snq, &r);
            } else if (aua12 / (fabsf(ua11r) + abs1(ua12)) <= avb12 / (fabsf(vb11r) + abs1(vb12))) {
                float _Complex neg_ua11r = -ua11r;
                float _Complex conj_ua12;
                __real__ conj_ua12 = __real__ ua12;
                __imag__ conj_ua12 = -__imag__ ua12;
                clartg_(&neg_ua11r, &conj_ua12, csq, snq, &r);
            } else {
                float _Complex neg_vb11r = -vb11r;
                float _Complex conj_vb12;
                __real__ conj_vb12 = __real__ vb12;
                __imag__ conj_vb12 = -__imag__ vb12;
                clartg_(&neg_vb11r, &conj_vb12, csq, snq, &r);
            }

            *csu = csl;
            *snu = -d1 * snl;
            *csv = csr;
            *snv = -d1 * snr;

        } else {
            float _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            ua21 = -conj_d1 * snl * (*a1);
            ua22 = -conj_d1 * snl * (*a2) + csl * (*a3);

            vb21 = -conj_d1 * snr * (*b1);
            vb22 = -conj_d1 * snr * (*b2) + csr * (*b3);

            aua22 = fabsf(snl) * abs1(*a2) + fabsf(csl) * fabsf(*a3);
            avb22 = fabsf(snr) * abs1(*b2) + fabsf(csr) * fabsf(*b3);

            if ((abs1(ua21) + abs1(ua22)) == 0.0f) {
                float _Complex conj_vb21;
                __real__ conj_vb21 = __real__ vb21;
                __imag__ conj_vb21 = -__imag__ vb21;
                float _Complex neg_conj_vb21 = -conj_vb21;
                float _Complex conj_vb22;
                __real__ conj_vb22 = __real__ vb22;
                __imag__ conj_vb22 = -__imag__ vb22;
                clartg_(&neg_conj_vb21, &conj_vb22, csq, snq, &r);
            } else if ((abs1(vb21) + abs1(vb22)) == 0.0f) {
                float _Complex conj_ua21;
                __real__ conj_ua21 = __real__ ua21;
                __imag__ conj_ua21 = -__imag__ ua21;
                float _Complex neg_conj_ua21 = -conj_ua21;
                float _Complex conj_ua22;
                __real__ conj_ua22 = __real__ ua22;
                __imag__ conj_ua22 = -__imag__ ua22;
                clartg_(&neg_conj_ua21, &conj_ua22, csq, snq, &r);
            } else if (aua22 / (abs1(ua21) + abs1(ua22)) <= avb22 / (abs1(vb21) + abs1(vb22))) {
                float _Complex conj_ua21;
                __real__ conj_ua21 = __real__ ua21;
                __imag__ conj_ua21 = -__imag__ ua21;
                float _Complex neg_conj_ua21 = -conj_ua21;
                float _Complex conj_ua22;
                __real__ conj_ua22 = __real__ ua22;
                __imag__ conj_ua22 = -__imag__ ua22;
                clartg_(&neg_conj_ua21, &conj_ua22, csq, snq, &r);
            } else {
                float _Complex conj_vb21;
                __real__ conj_vb21 = __real__ vb21;
                __imag__ conj_vb21 = -__imag__ vb21;
                float _Complex neg_conj_vb21 = -conj_vb21;
                float _Complex conj_vb22;
                __real__ conj_vb22 = __real__ vb22;
                __imag__ conj_vb22 = -__imag__ vb22;
                clartg_(&neg_conj_vb21, &conj_vb22, csq, snq, &r);
            }

            *csu = snl;
            *snu = d1 * csl;
            *csv = snr;
            *snv = d1 * csr;
        }

    } else {
        /* Lower triangular: C = A * adj(B) = ( a 0 ; c d ) */
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        c_val = (*a2) * (*b3) - (*a3) * (*b2);
        fc = cabsf(c_val);

        d1 = 1.0f;
        if (fc != 0.0f)
            d1 = c_val / fc;

        slasv2_(&a, &fc, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabsf(csr) >= fabsf(snr) || fabsf(csl) >= fabsf(snl)) {
            ua21 = -d1 * snr * (*a1) + csr * (*a2);
            ua22r = csr * (*a3);

            vb21 = -d1 * snl * (*b1) + csl * (*b2);
            vb22r = csl * (*b3);

            aua21 = fabsf(snr) * fabsf(*a1) + fabsf(csr) * abs1(*a2);
            avb21 = fabsf(snl) * fabsf(*b1) + fabsf(csl) * abs1(*b2);

            if ((abs1(ua21) + fabsf(ua22r)) == 0.0f) {
                float _Complex vb22r_c = vb22r;
                clartg_(&vb22r_c, &vb21, csq, snq, &r);
            } else if ((abs1(vb21) + fabsf(vb22r)) == 0.0f) {
                float _Complex ua22r_c = ua22r;
                clartg_(&ua22r_c, &ua21, csq, snq, &r);
            } else if (aua21 / (abs1(ua21) + fabsf(ua22r)) <= avb21 / (abs1(vb21) + fabsf(vb22r))) {
                float _Complex ua22r_c = ua22r;
                clartg_(&ua22r_c, &ua21, csq, snq, &r);
            } else {
                float _Complex vb22r_c = vb22r;
                clartg_(&vb22r_c, &vb21, csq, snq, &r);
            }

            float _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            *csu = csr;
            *snu = -conj_d1 * snr;
            *csv = csl;
            *snv = -conj_d1 * snl;

        } else {
            float _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            ua11 = csr * (*a1) + conj_d1 * snr * (*a2);
            float _Complex ua12_val = conj_d1 * snr * (*a3);

            vb11 = csl * (*b1) + conj_d1 * snl * (*b2);
            float _Complex vb12_val = conj_d1 * snl * (*b3);

            aua11 = fabsf(csr) * fabsf(*a1) + fabsf(snr) * abs1(*a2);
            avb11 = fabsf(csl) * fabsf(*b1) + fabsf(snl) * abs1(*b2);

            if ((abs1(ua11) + abs1(ua12_val)) == 0.0f) {
                clartg_(&vb12_val, &vb11, csq, snq, &r);
            } else if ((abs1(vb11) + abs1(vb12_val)) == 0.0f) {
                clartg_(&ua12_val, &ua11, csq, snq, &r);
            } else if (aua11 / (abs1(ua11) + abs1(ua12_val)) <= avb11 / (abs1(vb11) + abs1(vb12_val))) {
                clartg_(&ua12_val, &ua11, csq, snq, &r);
            } else {
                clartg_(&vb12_val, &vb11, csq, snq, &r);
            }

            *csu = snr;
            *snu = conj_d1 * csr;
            *csv = snl;
            *snv = conj_d1 * csl;
        }
    }
}