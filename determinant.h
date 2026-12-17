#ifndef determinant_h
#define determinant_h
#define TINY 1.0e-20

extern int nels, n_alpha, n_beta;
extern int mode;
extern double *ci;
extern int **civeca,**civecb;
extern double theta;

double determinant(double **a,int n,int *indx);
double doofus(struct evector *R);
double doofus_ground(struct evector *R);
double partialdoofus(struct evector *R,struct evector *old,int spin);


#undef TINY
#endif
