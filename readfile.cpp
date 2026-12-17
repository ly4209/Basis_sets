#include<string>
#include<fstream>
#include<iostream>
using namespace std;

extern int tnels;

bool readfile(double *dim, string name)
{
	int i;
	const char *str=(name.append(" input position.dat")).c_str();
	ifstream input;
	input.open(str);
	if(!input.is_open()) {cout<<"Error in opening input file..."<<endl; return 0;}
	for(i=0;i<tnels;i++)
		input>>dim[i];
	input.close();
	return 1;
}
