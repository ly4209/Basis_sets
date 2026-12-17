#ifndef symmetry_h
#define symmetry_h

extern int nels,n_alpha,n_beta,comb;
//extern string molecule;
extern struct connect *symm;

int readsymmetry(int &a);
void assignsymm(struct evector **R,int number,int time);
void releasesymm(struct connect *s);

#endif