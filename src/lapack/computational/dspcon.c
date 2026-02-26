/* DSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dspcon: no-underscore C alias for Fortran-convention dspcon_ */
void dspcon(int *info) {
    dspcon_(info);
}
