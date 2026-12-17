#ifndef permutation_h
#define permutation_h

extern int nels;
extern evector *configmax;
extern int n_alpha,n_beta;
extern int facalpha, facbeta;
extern char fc;
extern int fa,fb;
extern int *valence;

void subgroup(int *A,int ncut,int n);
void swap(int &a, int &b);
void transpose(int *R, int start, int end);
void recursion(struct evector *configtemp,int *R, int **result, int start, int number, int &j, int sign);
int dictionary(int *R,struct evector *O, struct evector **result, int start, int number, int &j,int total,int sign);
void allperm2(struct evector *A,struct evector *B,struct evector **config,int nv,int *loop,int &f,int &j,int judge);
int binarysearch(struct evector *array, int n,int value);

#endif