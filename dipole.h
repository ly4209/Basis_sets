#ifndef dipole_h
#define dipole_h

extern int nels,n_alpha,n_beta;
extern int N;
extern int timelength,trajectory;
extern struct centre *nucleus;
extern string molecule;

void charge(double &x,double &y,double &z);
void dipolemoment(struct evector **R,double x,double y,double z);

#endif
