#ifndef gaussram_h
#define gaussram_h

extern int seed;

void xtconfig(struct evector A,struct evector &B,double gap);
double gaussrand(double e,double nu);

#endif