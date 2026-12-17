#ifndef hungarian_h
#define hungarian_h

extern int nels,n_alpha,n_beta,fa,fb,timelength,trajectory;
extern struct evector **average,***coor;
extern char fc;

bool hungarian_appro(struct evector *home,struct evector *target,int start,int end);
bool hungarian(struct evector *home,struct evector *target,int start,int end);
bool advanced_H(struct evector *home, struct evector *target,int start,int end);
bool checkzero(double **m,int dim);
void findzero(double **m,int dim,int *urr,int *cc,int &li);
void costmatrix(double **m,int dim,int start,int end, struct evector *target);
void hun(double **hm,int n,int *urr,int *cc);

#endif