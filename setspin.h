#ifndef setspin_h
#define setspin_h

extern int N,nels,n_alpha,n_beta;
extern int multi;
extern int *valence;
extern struct centre *nucleus;

void setspin();
void setvalence(struct evector *R,struct centre *nu, int &ca, int &cb,char act);

#endif
