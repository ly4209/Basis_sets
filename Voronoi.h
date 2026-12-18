#ifndef Voronoi_h
#define Voronoi_h

extern int **permalpha,**permbeta,*valence;
extern int fa,fb;
extern double **distalpha,**distbeta;
extern int nels, n_alpha, n_beta;
extern char fc;
extern struct evector *configmax;

void updateV(struct evector *R, int npal, int npbe, double *dista,double *distb);
void genV(struct evector *R, int **alpha, int **beta);
double distance(struct evector *perm,struct evector *valence,int begin,int end);
void sort(int n, double *ra, int **rb,int nv);

#endif

