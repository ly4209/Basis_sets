#ifndef dvms_h
#define dvms_h

extern int nels,timelength,trajectory,seed,facalpha,facbeta;
extern int n_alpha,n_beta,fa,fb;
extern int **permalpha,**permbeta;
extern int *valence;
extern double **distalpha,**distbeta;
extern struct evector **average, ***coor;
extern string molecule;
extern struct centre *nucleus;
extern char fc;
//double **matrixalpha;
//double **matrixbeta;

void getaverage(struct evector **aver,struct evector ***coo,int trajectory,int current,int start,int end);
void dvms(struct evector *R,double variance,int symm);

#endif