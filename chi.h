#ifndef chi_h
#define chi_h
#define pi 3.141592654

extern int nbasis,nels,counter,N;
extern double **c,**cbeta;
extern struct basis_function *basis;
extern struct centre *nucleus;

double chi(struct basis_function A,struct evector B);
double phi(int A,struct evector B);
double phibeta(int A,struct evector B);
double chi(struct basis_function A,struct evector B);
double chi_tzv(struct basis_function A,struct evector B);
double chi_ccpvtz(struct basis_function A,struct evector B);
double chi_31dp(struct basis_function A,struct evector B); //this includes 31,31d,31dp
double chi_311d(struct basis_function A,struct evector B);   //this includes 311,311d
double chi_31dddp(struct basis_function A,struct evector B);   //this includes 31++dp,31+d,31++d
double chi_31ddp(struct basis_function A,struct evector B);   //this includes 31+dp
double chi_311dddp(struct basis_function A,struct evector B); //this is 311++dp, includes 311+d,311++d
double chi_311ddp(struct basis_function A,struct evector B); //this is 311+dp


#endif
	

