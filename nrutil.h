#ifndef nrutil_h
#define nrutil_h

float *vector(long nl,long nh);
int *ivector(long nl,long nh);
unsigned char *cvector(long nl,long nh);
unsigned long *lvector(long nl,long nh);
double *dvector(long nl,long nh);
float **matrix(long nrl,long nrh,long ncl,long nch);
double **dmatrix(long nrl,long nrh,long ncl,long nch);
int **imatrix(long nrl,long nrh,long ncl,long nch);
float ***f3rensor(long nrl,long nrh,long ncl,long nch,long ndl,long ndh);
void free_vector(float *v);
void free_ivector(int *v);
void free_cvector(unsigned char *v);
void free_lvector(unsigned long *v);
void free_dvector(double *v);
void free_matrix(float **m,long nrl,long nrh,long ncl,long nch);
void free_dmatrix(double **m,long nrl,long nrh,long ncl,long nch);
void free_imatrix(int **m,long nrl,long nrh,long ncl,long nch);
void free_submatrix(float **b,long nrl,long nrh,long ncl,long nch);
void free_f3tensor(float ***t,long nrl,long nrh,long ncl,long nch,long ndl,long ndh);

#endif

