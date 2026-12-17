#ifndef output_h
#define output_h

extern struct evector **average,***coor, ***multi_average;
extern int nels,N,n_alpha,n_beta;
extern int seedflag;
extern int timelength,trajectory;
extern int multiV;
extern string molecule;
extern int *valence;

void povray(string s,struct evector ***coor,struct evector **average,int steps,int row,int column);
void multi_povray(string s,struct evector ***coor,struct evector ***multi_average,int steps,int row,int column,int multi);
void tra(string name, struct evector **in,int time, int begin, int end);
void tra2(string name,struct evector ***in,int time,int begin,int end);
void multi_output(int flag);
void multi_tra(string name,struct evector ***multi_in,int time,int begin,int end);
void lastaverage(string name, struct evector **in, int time, int begin, int end);
void multi_lastaverage(string name,struct evector ***multi_in,int time,int begin, int end);
void maxoutput(struct evector *R, string name);
void permout(int **ina,int **inb,int ra,int rb,int ca,int cb);
void multi_wfn(struct evector ***multi_aver);


#endif
