#ifndef myheader_h
#define myheader_h
#include<cstdio>
#include<string>
#include<cstdlib>
using namespace std;

extern struct evector 
{
	double x,y,z;
	int label;
	string spin;
} *config;

extern struct evector *config1;
extern struct evector *configequil;
extern struct evector *configmax;
extern struct evector *configextra;

extern struct centre 
{
	string name;
	double charge;
	struct evector r;
} *nucleus;


extern struct basis_function 
{
	string element;
	int centre;
	string descriptor;
	int index;
	int number;
} *basis;


extern struct connect
{
	int p1;
	int p2;
	char type;
	string plane;
	int middle;
}*symm;



#endif 


