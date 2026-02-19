#include <math.h>

/* Utility functions for LAPACK */

/* SLAMCH - Machine precision constants (stub) */
float slamch_ref(char cmach) { return 0.0f; }

/* DLAMCH - Machine precision constants double (stub) */
double dlamch_ref(char cmach) { return 0.0; }

/* ILAENV - Environment inquiry (stub) */
int ilaenv_ref(int ispec, const char *name, const char *opts, int n1, int n2, int n3, int n4) { return 0; }

/* LSAME - Compare strings (case-insensitive) (stub) */
int lsame_ref(char ca, char cb) { return 0; }

/* SLASRT - Sort vector (stub) */
void slasrt_ref(char id, int n, float *d) { }

/* DLASRT - Sort vector double (stub) */
void dlasrt_ref(char id, int n, double *d) { }
