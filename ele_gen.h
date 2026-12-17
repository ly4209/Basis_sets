#ifndef ele_gen_h
#define ele_gen_h

extern int turn;
extern int seed;
extern struct centre *nucleus;
extern int N,nels,n_alpha,n_beta;

double ran1(int &idum);
void ranevector(struct evector &R);
void ele_gen(struct evector *R);


#endif
