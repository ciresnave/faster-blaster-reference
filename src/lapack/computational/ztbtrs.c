/* ZTBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztbtrs: no-underscore C alias for Fortran-convention ztbtrs_ */
void ztbtrs(int *info) {
    ztbtrs_(info);
}
