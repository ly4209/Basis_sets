#ifndef shared_h
#define shared_h

struct evector vecsum(struct evector A,struct evector B);
struct evector vecsub(struct evector A,struct evector B);
double vecsize(struct evector A);
struct evector vecscale(double A, struct evector B);
double dotprod(struct evector A,struct evector B);
void shift(struct evector &A,struct evector B);
int judge(struct evector A,struct evector B);
void replace(struct evector &A,int m,double v);
void swap2electrons(struct evector &A,struct evector &B);
void setzero(struct evector &A);

#endif