/* DPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dptcon: no-underscore C alias for Fortran-convention dptcon_ */
void dptcon(int *info) {
    dptcon_(info);
}
