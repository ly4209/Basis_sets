#ifndef kinetic_h
#define kinetic_h

extern int nels,tnels,n_alpha,n_beta,nbasis,nconf;
extern int **civeca,**civecb;
extern double *ci;
extern struct basis_function *basis;
extern struct centre *nucleus;
extern int trajectory,timelength;
extern string molecule;

void kinetic(struct evector *R,double *ke,int start,int end);
double kinetic2(int A, struct evector *R); 
void KE(struct evector **R,int start,int end);
double d2gto(int x,int y,int z,double coe,double zeta,struct evector R);
double d2chi(struct basis_function *A, struct evector B);
double d2phi(int A, struct evector B);

#endif
