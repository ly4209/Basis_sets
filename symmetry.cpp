#include<iostream>
#include<fstream>
#include<string.h>
#include<cmath>
#include"shared.h"
#include"symmetry.h"
#include"myheader.h"

using namespace std;

void releasesymm(struct connect *s)
{
	delete []s;
	s=NULL;
	return;
}

int readsymmetry(int &a)
{
	int i;
	ifstream input;
	string word;
	int number;
	input.open("symmetry_info.dat");
	if(!input.is_open()) return 0;
	input>>word;
	input>>number;
	a=number;
	symm=new connect[number];
	for(i=0;i<number;i++)
	{
		input>>symm[i].p1>>symm[i].p2;
		input>>symm[i].type; cout<<symm[i].type; 
		if(symm[i].type=='P') input>>symm[i].plane;
		else if(symm[i].type=='D') input>>symm[i].middle;
		else if(symm[i].type=='A') input>>symm[i].middle;
	}
	input.close();
	return 0;
}

void assignsymm(struct evector **R,int number,int time)
{
	int i;
	double x,y,z;
	for(i=0;i<number;i++)
	{
	switch(symm[i].type)
	{
	case 'P':
		if(symm[i].p2==-1)
		{
			if(strcmp(symm[i].plane.data(),"xy")==0) R[time][symm[i].p1].z=0.0;
			if(strcmp(symm[i].plane.data(),"xz")==0) R[time][symm[i].p1].y=0.0;
			if(strcmp(symm[i].plane.data(),"yz")==0) R[time][symm[i].p1].x=0.0;
			if(strcmp(symm[i].plane.data(),"x")==0) {R[time][symm[i].p1].y=0.0; R[time][symm[i].p1].z=0.0;}
			if(strcmp(symm[i].plane.data(),"y")==0) {R[time][symm[i].p1].x=0.0; R[time][symm[i].p1].z=0.0;}
			if(strcmp(symm[i].plane.data(),"z")==0) {R[time][symm[i].p1].y=0.0; R[time][symm[i].p1].x=0.0;}
			if(strcmp(symm[i].plane.data(),"origin")==0) {R[time][symm[i].p1].x=0.0; R[time][symm[i].p1].y=0.0; R[time][symm[i].p1].z=0.0;}
		}
		else
		{
			x=0.5*(fabs(R[time][symm[i].p1].x)+fabs(R[time][symm[i].p2].x));
			y=0.5*(fabs(R[time][symm[i].p1].y)+fabs(R[time][symm[i].p2].y));
			z=0.5*(fabs(R[time][symm[i].p1].z)+fabs(R[time][symm[i].p2].z));
			R[time][symm[i].p1].x=((R[time][symm[i].p1].x>=0.0)? x:-x);
			R[time][symm[i].p2].x=((R[time][symm[i].p2].x>=0.0)? x:-x);
			R[time][symm[i].p1].y=((R[time][symm[i].p1].y>=0.0)? y:-y);
			R[time][symm[i].p2].y=((R[time][symm[i].p2].y>=0.0)? y:-y);
			R[time][symm[i].p1].z=((R[time][symm[i].p1].z>=0.0)? z:-z);
			R[time][symm[i].p2].z=((R[time][symm[i].p2].z>=0.0)? z:-z);
		}
		break;
	case 'D':
		x=0.5*(R[time][symm[i].p1].x+R[time][symm[i].p2].x);
		y=0.5*(R[time][symm[i].p1].y+R[time][symm[i].p2].y);
		z=0.5*(R[time][symm[i].p1].z+R[time][symm[i].p2].z);
		if(symm[i].middle>=0)
		{
			R[time][symm[i].p1].x=R[time][symm[i].p1].x+R[time][symm[i].middle].x-x;
			R[time][symm[i].p2].x=R[time][symm[i].p2].x+R[time][symm[i].middle].x-x;
			R[time][symm[i].p1].y=R[time][symm[i].p1].y+R[time][symm[i].middle].y-y;
			R[time][symm[i].p2].y=R[time][symm[i].p2].y+R[time][symm[i].middle].y-y;
			R[time][symm[i].p1].z=R[time][symm[i].p1].z+R[time][symm[i].middle].z-z;
			R[time][symm[i].p2].z=R[time][symm[i].p2].z+R[time][symm[i].middle].z-z;
		}
		else 
		{
			R[time][symm[i].p1].x=R[time][symm[i].p2].x=x;
			R[time][symm[i].p1].y=R[time][symm[i].p2].y=y;
			R[time][symm[i].p1].z=R[time][symm[i].p2].z=z;
		}
		break;
    default:
		cout<<"Some types are unrecognised, please check the info file..."<<endl;
		break;
	}
	}
	return;
}

