#ifndef read_gamess_h
#define read_gamess_h

extern int nbasis,nels,counter,N,frame;
extern int multi;
extern int mode;
extern double **c,**cbeta;
extern struct basis_function *basis;
extern struct centre *nucleus;
extern string molecule;

void read_gamess();
void read_mcscfgamess();

#endif