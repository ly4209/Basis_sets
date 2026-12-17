#ifndef derivative_h
#define derivative_h

extern double maxwavefunction;
extern int tnels,nels;
extern struct evector *configmax;
extern struct evector *configextra;

double psidii(double x1,int i,double d,struct evector *R);
double psidij(double x1,double x2,int i,int j,double d1,double d2,struct evector *R);
void derivative(struct evector *R,double **maxder,int start,int end);
void gradientcal(struct evector *R,double *res,int dim,int le,double func(struct evector *));
bool steepestdel(struct evector *Rori,struct evector *Rold,struct evector *Rnew,int dim,double func(struct evector *));
void gradient(struct evector *R);


#endif