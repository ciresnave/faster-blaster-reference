/* ZTPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztpcon: no-underscore C alias for Fortran-convention ztpcon_ */
void ztpcon(int *info) {
    ztpcon_(info);
}
