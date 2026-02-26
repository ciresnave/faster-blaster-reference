/* CTBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctbtrs: no-underscore C alias for Fortran-convention ctbtrs_ */
void ctbtrs(int *info) {
    ctbtrs_(info);
}
