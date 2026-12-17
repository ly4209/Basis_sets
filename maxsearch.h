#ifndef maxsearch_h
#define maxsearch_h

extern struct evector *config1;
extern int nels,tnels;

void linmin(double *p,double *xi,int n, double &fret);
double fldim(double x);
void mnbrak(double &ax,double &bx,double &cx,double &fa,double &fb,double &fc,double func(double));
double brent(double ax,double bx,double cx,double tol,double &xmin,double func(double));
double sgn(double a);
void erase(double pbar[],double prr[],double pr[],int n);
void powell(double *p,double **xi,int n,double ftol,int &iter,double &fret,double func2(double *));


#endif
