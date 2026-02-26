/* STGSJA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stgsja_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgsja: no-underscore C alias for Fortran-convention stgsja_ */
void stgsja(int *info) {
    stgsja_(info);
}
